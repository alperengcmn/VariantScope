from __future__ import annotations

import shutil
import stat
import sys
from pathlib import Path

import pytest

from tests.conftest import COHORT, FASTA, GFF3, HEADER, MakeVCF, record
from variantscope.annotation import (
    NOT_ANNOTATED,
    SEVERITY,
    Span,
    Transcript,
    affected_span,
    annotate_gff3,
    annotate_with_tool,
    annotated_lines,
    canonical_term,
    consequence_category,
    lookup_clinvar,
    most_severe,
    parse_embedded,
    predicted_impact,
    read_gff3,
    transcript_terms,
    vep_allele,
)
from variantscope.config import AnnotationConfig
from variantscope.exceptions import AnnotationError, InputFileError, ToolUnavailableError
from variantscope.external import run_bcftools
from variantscope.parser import read_vcf

GFF = """##gff-version 3
1\tt\tgene\t11\t50\t.\t+\t.\tID=gene:G1;Name=ALPHA;biotype=protein_coding
1\tt\tmRNA\t11\t50\t.\t+\t.\tID=transcript:T1;Parent=gene:G1;biotype=protein_coding
1\tt\texon\t11\t20\t.\t+\t.\tParent=transcript:T1
1\tt\texon\t31\t50\t.\t+\t.\tParent=transcript:T1
1\tt\tCDS\t15\t20\t.\t+\t0\tID=c;Parent=transcript:T1
1\tt\tCDS\t31\t40\t.\t+\t0\tID=c;Parent=transcript:T1
1\tt\tncRNA_gene\t45\t58\t.\t-\t.\tID=gene:G2;Name=BETA%3B1;biotype=lncRNA
1\tt\tlnc_RNA\t45\t58\t.\t-\t.\tID=transcript:T2;Parent=gene:G2;biotype=lncRNA
1\tt\texon\t45\t58\t.\t-\t.\tParent=transcript:T2
bad line
1\tt\tgene\t9\t3\t.\t+\t.\tID=x
##FASTA
>1
"""
CONFIG = AnnotationConfig(upstream_window=5, downstream_window=5)


@pytest.fixture
def gff(tmp_path: Path) -> Path:
    path = tmp_path / "g.gff3"
    path.write_text(GFF)
    return path


def test_gff3_parsing(gff: Path) -> None:
    models = read_gff3(gff)
    alpha, beta = models.genes
    assert (alpha.id, alpha.name, alpha.start, alpha.end, alpha.strand) == ("G1", "ALPHA", 11, 50, "+")
    assert beta.name == "BETA;1"  # percent-encoding is decoded
    transcript = alpha.transcripts["transcript:T1"]
    assert transcript.exons == [(11, 20), (31, 50)]
    assert transcript.cds == [(15, 20), (31, 40)]
    assert [n for n, _ in models.skipped_lines] == [11, 12]


def test_gene_overlap_uses_closed_coordinates(gff: Path) -> None:
    models = read_gff3(gff)

    def ids(start: int, end: int) -> list[str]:
        return [g.id for g in models.overlapping("1", start, end)]

    assert ids(10, 10) == []
    assert ids(11, 11) == ["G1"]
    assert ids(45, 50) == ["G1", "G2"]
    assert ids(51, 51) == ["G2"]
    assert ids(1, 99) == ["G1", "G2"]
    assert models.overlapping("2", 1, 99) == []


@pytest.mark.parametrize(
    ("position", "plus", "minus"),
    [
        (11, "5_prime_UTR_variant", "3_prime_UTR_variant"),
        (14, "5_prime_UTR_variant", "3_prime_UTR_variant"),
        (15, "coding_sequence_variant", "coding_sequence_variant"),
        (20, "coding_sequence_variant", "coding_sequence_variant"),
        (21, "splice_donor_variant", "splice_acceptor_variant"),
        (22, "splice_donor_variant", "splice_acceptor_variant"),
        (23, "intron_variant", "intron_variant"),
        (28, "intron_variant", "intron_variant"),
        (29, "splice_acceptor_variant", "splice_donor_variant"),
        (30, "splice_acceptor_variant", "splice_donor_variant"),
        (31, "coding_sequence_variant", "coding_sequence_variant"),
        (41, "3_prime_UTR_variant", "5_prime_UTR_variant"),
    ],
)
def test_positions_within_a_transcript(gff: Path, position: int, plus: str, minus: str) -> None:
    model = read_gff3(gff).genes[0].transcripts["transcript:T1"]
    assert transcript_terms(Span(position, position), model, "+") == (plus,)
    assert transcript_terms(Span(position, position), model, "-") == (minus,)


def test_spans_and_insertions(gff: Path) -> None:
    model = read_gff3(gff).genes[0].transcripts["transcript:T1"]
    assert transcript_terms(Span(19, 24), model, "+") == (
        "splice_donor_variant",
        "coding_sequence_variant",
        "intron_variant",
    )
    assert transcript_terms(Span(16, 17, insertion=True), model, "+") == ("coding_sequence_variant",)
    assert transcript_terms(Span(22, 23, insertion=True), model, "+") == ("intron_variant",)
    assert transcript_terms(Span(20, 21, insertion=True), model, "+") == ("splice_region_variant",)
    noncoding = Transcript("n", None, 1, 9, exons=[(1, 9)])
    assert transcript_terms(Span(3, 3), noncoding, "+") == ("non_coding_transcript_exon_variant",)


@pytest.mark.parametrize(
    ("row", "span"),
    [
        ("1 10 . A G . . .", Span(10, 10)),
        ("1 10 . ACG ATG . . .", Span(11, 11)),
        ("1 10 . ACG A . . .", Span(11, 12)),
        ("1 10 . A ATT . . .", Span(10, 11, insertion=True)),
        ("1 10 . A <DEL> . . END=20", Span(11, 20)),
        ("1 10 . A <DEL> . . SVLEN=-5", Span(11, 15)),
        ("1 10 . A <DUP> . . .", Span(10, 10)),
        ("1 10 . A <INS> . . .", Span(10, 11, insertion=True)),
        ("1 10 . A A]2:5] . . .", Span(10, 10)),
        ("1 10 . A * . . .", None),
    ],
)
def test_affected_span(row: str, span: Span | None) -> None:
    assert affected_span(record(row), 1) == span


def test_gff3_annotation(gff: Path, make_vcf: MakeVCF) -> None:
    rows = ["1 2 . A G . . .", "1 8 . A G . . .", "1 16 . A G,T . . .", "1 47 . A G . . .", "1 60 . A G . . .", "2 5 . A G . . .",
            "1 48 . A * . . ."]  # fmt: skip
    data = read_vcf(make_vcf(rows))
    found = annotate_gff3(data, read_gff3(gff), CONFIG)
    summary = [(a.record_index, a.allele_index, a.terms[0], a.gene_id) for a in found.records]
    assert summary == [
        (0, 1, "intergenic_variant", None),
        (1, 1, "upstream_gene_variant", "G1"),
        (2, 1, "coding_sequence_variant", "G1"),
        (2, 2, "coding_sequence_variant", "G1"),
        (3, 1, "3_prime_UTR_variant", "G1"),  # inside both genes: neither is dropped
        (3, 1, "non_coding_transcript_exon_variant", "G2"),
        (4, 1, "upstream_gene_variant", "G2"),  # right of a minus-strand gene
    ]
    assert found.kind == "positional"
    assert any("contig(s) 2" in n for n in found.notes)
    assert any("2 GFF3 line(s) were unusable" in n for n in found.notes)
    assert not {t for a in found.records for t in a.terms} & {"missense_variant", "stop_gained", "synonymous_variant"}


def test_gff3_dialects(tmp_path: Path) -> None:
    path = tmp_path / "p.gff3"
    path.write_text(
        "c\tR\tgene\t1\t90\t.\t-\t.\tID=gene-a;gene=dnaA\nc\tR\tCDS\t1\t90\t.\t-\t0\tID=cds-1;Parent=gene-a\n"
        "c\tR\tgene\t100\t120\t.\t+\t.\tID=gene-b\nc\tR\tgene\t1\t2\t.\t+\t.\tName=q\nc\tR\tgene\t1\t2\t.\t+\t.\tID=gene-b\n"
    )
    models = read_gff3(path)
    first, second = models.genes
    assert (first.id, first.name) == ("a", "dnaA")
    assert transcript_terms(Span(5, 5), next(iter(first.transcripts.values())), "-") == ("coding_sequence_variant",)
    assert second.transcripts == {}
    assert len(models.skipped_lines) == 2
    path.write_text("not gff\n")
    with pytest.raises(InputFileError, match="no gene features"):
        read_gff3(path)


def test_gene_without_transcript(tmp_path: Path, make_vcf: MakeVCF) -> None:
    path = tmp_path / "g.gff3"
    path.write_text("1\tx\tgene\t1\t30\t.\t+\t.\tID=g\n")
    found = annotate_gff3(read_vcf(make_vcf(["1 5 . A G . . ."])), read_gff3(path), CONFIG)
    assert found.records[0].terms == ("gene_variant",)


def test_consequence_terms() -> None:
    required = {
        "synonymous_variant": "Synonymous", "missense_variant": "Missense", "stop_gained": "Stop gained",
        "stop_lost": "Stop lost", "frameshift_variant": "Frameshift", "inframe_insertion": "In-frame insertion",
        "inframe_deletion": "In-frame deletion", "splice_donor_variant": "Splice donor",
        "splice_acceptor_variant": "Splice acceptor", "intron_variant": "Intronic", "intergenic_variant": "Intergenic",
        "upstream_gene_variant": "Upstream", "downstream_gene_variant": "Downstream",
    }  # fmt: skip
    assert {t: consequence_category([t]) for t in required} == required
    assert most_severe(["intron_variant", "stop_gained", "missense_variant"]) == "stop_gained"
    assert predicted_impact(["intron_variant", "missense_variant"]) == "MODERATE"
    assert consequence_category([]) == NOT_ANNOTATED
    assert predicted_impact(["novel_term"]) == "UNKNOWN"
    assert consequence_category(["novel_term"]) == "Other"
    assert canonical_term("disruptive_inframe_deletion") == "inframe_deletion"
    assert len({t for t, _ in SEVERITY}) == len(SEVERITY)


def header_with(definition: str) -> list[str]:
    return [*HEADER, definition]


def test_snpeff_field(make_vcf: MakeVCF) -> None:
    header = header_with('##INFO=<ID=ANN,Number=.,Type=String,Description="Functional annotations">')
    ann = ("T|missense_variant&splice_region_variant|MODERATE|ALPHA|G1|transcript|T1.1|protein_coding|2/5|c.10A>T|p.Lys4Asn|1|1|1||,"
           "G|intergenic_region|MODIFIER||||||||||||")  # fmt: skip
    data = read_vcf(make_vcf([f"1 5 . A G,T . . ANN={ann}", "1 6 . A G . . ."], header=header))
    found = parse_embedded(data)
    assert found is not None
    first, second = found.records
    assert (first.allele_index, first.gene_id, first.gene_name, first.transcript_id) == (2, "G1", "ALPHA", "T1.1")
    assert (first.impact, first.impact_source, first.hgvs_c, first.hgvs_p) == (
        "MODERATE",
        "SnpEff",
        "c.10A>T",
        "p.Lys4Asn",
    )
    assert first.category == "Missense"
    assert (second.allele_index, second.terms, second.gene_id) == (1, ("intergenic_variant",), None)
    broken = read_vcf(make_vcf(["1 5 . A G . . ANN=G|x"], header=header))
    with pytest.raises(AnnotationError, match="ANN entry"):
        parse_embedded(broken)


def test_vep_field(make_vcf: MakeVCF) -> None:
    fmt = "Allele|Consequence|IMPACT|SYMBOL|Gene|Feature|BIOTYPE|HGVSc|HGVSp"
    header = header_with(f'##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations. Format: {fmt}">')
    row = "1 5 . AT A,ATG . . CSQ=-|frameshift_variant|HIGH|ALPHA|G1|T1|protein_coding||,TG|stop_gained|||G1|T1|||,?|intron_variant|||G1|T1|||"
    found = parse_embedded(read_vcf(make_vcf([row], header=header)))
    assert found is not None
    assert [a.allele_index for a in found.records] == [1, 2, None]
    assert [a.impact for a in found.records] == ["HIGH", "HIGH", "MODIFIER"]
    assert [a.impact_source for a in found.records] == ["VEP", "Ensembl term ranking", "Ensembl term ranking"]
    assert "could not be tied" in found.notes[0]
    with pytest.raises(AnnotationError, match="header declares 9"):
        parse_embedded(read_vcf(make_vcf(["1 5 . A G . . CSQ=a|b"], header=header)))
    with pytest.raises(AnnotationError, match="does not describe"):
        parse_embedded(read_vcf(make_vcf(["1 5 . A G . . CSQ=a|b"])))


def test_vep_allele_spelling() -> None:
    assert vep_allele("A", ("G", "T")) == ["G", "T"]
    assert vep_allele("AT", ("A",)) == ["-"]
    assert vep_allele("A", ("AT", "*")) == ["T", "*"]
    assert vep_allele("AT", ("GT",)) == ["GT"]


def test_bcsq_field(make_vcf: MakeVCF) -> None:
    rows = [
        "1 5 . A G . . BCSQ=*missense|ALPHA|T1|protein_coding|+|4K>4N|10A>G",
        "1 6 . A G . . BCSQ=@5",
        "1 7 . A G,T . . BCSQ=intron|ALPHA||protein_coding",
    ]
    found = parse_embedded(read_vcf(make_vcf(rows)))
    assert found is not None
    assert [(a.terms, a.allele_index) for a in found.records] == [
        (("missense_variant",), 1),
        (("intron_variant",), None),
    ]
    assert (found.records[0].hgvs_p, found.records[0].hgvs_c) == ("4K>4N", "10A>G")
    assert parse_embedded(read_vcf(make_vcf(["1 5 . A G . . ."]))) is None


def test_csq_agrees_with_gff3_overlap() -> None:
    """Two independent implementations must place alleles in the same transcript regions."""
    pytest.importorskip("pysam")
    data = read_vcf(COHORT)
    tool = annotate_with_tool(data, "csq", CONFIG, FASTA, GFF3)
    assert tool.kind == "consequence"
    overlap = annotate_gff3(data, read_gff3(GFF3), CONFIG)
    region = {
        "missense_variant": "coding", "synonymous_variant": "coding", "stop_gained": "coding", "frameshift_variant": "coding",
        "inframe_insertion": "coding", "inframe_deletion": "coding", "start_lost": "coding", "coding_sequence_variant": "coding",
        "5_prime_UTR_variant": "utr5", "3_prime_UTR_variant": "utr3", "intron_variant": "intron",
    }  # fmt: skip

    def regions(items):  # type: ignore[no-untyped-def]
        out = {}
        for a in items:
            if a.terms[0] in region and len(a.terms) == 1 and a.biotype == "protein_coding":
                out.setdefault((a.record_index, a.allele_index, a.gene_id), set()).add(region[a.terms[0]])
        return {k: v for k, v in out.items() if len(v) == 1}

    ours, theirs = regions(overlap.records), regions(tool.records)
    shared = ours.keys() & theirs.keys()
    assert len(shared) > 250
    assert all(ours[k] == theirs[k] for k in shared)


def test_csq_effects_on_a_known_codon(tmp_path: Path, make_vcf: MakeVCF) -> None:
    """ATG AAA TGG TAA: the effects of three changes are known from the genetic code."""
    pytest.importorskip("pysam")
    fasta = tmp_path / "s.fa"
    fasta.write_text(">1\n" + "C" * 9 + "ATGAAATGGTAA" + "C" * 39 + "\n")
    gff = tmp_path / "s.gff3"
    attrs = "biotype=protein_coding"
    lines = [f"1\tx\tgene\t10\t21\t.\t+\t.\tID=gene:G;Name=N;{attrs}", f"1\tx\tmRNA\t10\t21\t.\t+\t.\tID=transcript:T;Parent=gene:G;{attrs}",
             "1\tx\texon\t10\t21\t.\t+\t.\tParent=transcript:T", "1\tx\tCDS\t10\t21\t.\t+\t0\tID=CDS:P;Parent=transcript:T"]  # fmt: skip
    gff.write_text("##gff-version 3\n" + "\n".join(lines) + "\n")
    rows = [
        "1 15 . A G,C . . . GT 1/2",
        "1 18 . G A . . . GT 0/1",
        "1 13 . A AC . . . GT 0/1",
        "1 14 . A <DEL> . . END=16 GT 0/1",
    ]
    found = annotate_with_tool(read_vcf(make_vcf(rows, ["S"])), "csq", CONFIG, fasta, gff)
    effects = {(a.record_index, a.allele_index): a.category for a in found.records}
    # AAG = Lys (synonymous), AAC = Asn (missense), TGA = stop, 1 bp insertion = frameshift
    assert effects == {(0, 1): "Synonymous", (0, 2): "Missense", (1, 1): "Stop gained", (2, 1): "Frameshift"}
    assert found.records[0].gene_id == "G"
    assert "not submitted" in found.notes[0]


def fake_tool(folder: Path, body: str) -> str:
    path = folder / "tool"
    path.write_text(f"#!{sys.executable}\nimport sys\n{body}\n")
    path.chmod(path.stat().st_mode | stat.S_IXUSR)
    return str(path)


@pytest.mark.skipif(sys.platform == "win32", reason="uses a shebang script")
def test_mocked_snpeff_and_vep(tmp_path: Path, make_vcf: MakeVCF) -> None:
    data = read_vcf(make_vcf(["1 5 . A G,T . . SECRET=1 GT 0/1"], ["patient"]))
    snpeff = fake_tool(
        tmp_path,
        "text = open(sys.argv[-1]).read()\nassert 'patient' not in text and 'SECRET' not in text\n"
        "for line in text.splitlines():\n"
        "    f = line.split('\\t')\n"
        "    if not line.startswith('#'): f[7] = f'ANN={f[4]}|stop_gained|HIGH|N|G|transcript|T|protein_coding|1/1|c.1|p.1|||||'\n"
        "    print('\\t'.join(f))",
    )
    config = AnnotationConfig(snpeff_executable=snpeff, snpeff_database="db1")
    found = annotate_with_tool(data, "snpeff", config)
    assert [(a.record_index, a.allele_index, a.source) for a in found.records] == [
        (0, 1, "SnpEff (db1)"),
        (0, 2, "SnpEff (db1)"),
    ]

    vep = fake_tool(
        tmp_path,
        "a = sys.argv\nout = open(a[a.index('-o') + 1], 'w')\nassert a[a.index('--fork') + 1] == '2'\n"
        "for line in open(a[a.index('-i') + 1]):\n"
        "    f = line.rstrip().split('\\t')\n"
        "    if line.startswith('#CHROM'):\n"
        "        out.write('##INFO=<ID=CSQ,Number=.,Type=String,Description=\"x Format: Allele|Consequence|Gene\">\\n')\n"
        "    if not line.startswith('#'): f[7] = f'CSQ={f[4]}|missense_variant|G'\n"
        "    out.write('\\t'.join(f) + '\\n')",
    )
    found = annotate_with_tool(data, "vep", AnnotationConfig(vep_executable=vep), threads=2)
    assert [(a.allele_index, a.impact, a.gene_id) for a in found.records] == [
        (1, "MODERATE", "G"),
        (2, "MODERATE", "G"),
    ]

    failing = fake_tool(tmp_path, "sys.exit('database missing')")
    with pytest.raises(AnnotationError, match="database missing"):
        annotate_with_tool(data, "vep", AnnotationConfig(vep_executable=failing))
    slow = fake_tool(tmp_path, "import time; time.sleep(9)")
    with pytest.raises(AnnotationError, match="time limit"):
        annotate_with_tool(data, "vep", AnnotationConfig(vep_executable=slow, timeout_seconds=1))


def test_tool_errors(make_vcf: MakeVCF, tmp_path: Path) -> None:
    data = read_vcf(make_vcf(["1 5 . A G . . ."]))
    with pytest.raises(ToolUnavailableError, match="not installed"):
        annotate_with_tool(data, "vep", AnnotationConfig(vep_executable="no-such-vep"))
    with pytest.raises(AnnotationError, match="snpeff_database"):
        annotate_with_tool(data, "snpeff", CONFIG)
    with pytest.raises(AnnotationError, match="needs both"):
        annotate_with_tool(data, "csq", CONFIG)
    with pytest.raises(AnnotationError, match="Unknown"):
        annotate_with_tool(data, "magic", CONFIG)
    with pytest.raises(InputFileError, match="not found"):
        annotate_with_tool(data, "csq", CONFIG, tmp_path / "absent.fa", GFF3)
    empty = tmp_path / "e.gff3"
    empty.write_text("")
    with pytest.raises(InputFileError, match="no gene features"):
        annotate_with_tool(data, "csq", CONFIG, FASTA, empty)


def test_bcftools_failure_is_readable(tmp_path: Path) -> None:
    pytest.importorskip("pysam")
    with pytest.raises(AnnotationError, match="bcftools view failed"):
        run_bcftools("view", [str(tmp_path / "absent.vcf")])


def test_clinvar_lookup(tmp_path: Path, make_vcf: MakeVCF) -> None:
    clinvar = tmp_path / "clinvar.vcf"
    clinvar.write_text(
        "##x\n#CHROM\n1\t5\t111\tA\tG\t.\t.\tCLNSIG=Benign;CLNREVSTAT=no_assertion;CLNDN=x\n"
        "1\t5\t222\tA\tC\t.\t.\tCLNSIG=Pathogenic\n1\t7\t333\tCTT\tCT\t.\t.\tCLNSIG=Uncertain_significance\nshort\n"
    )
    data = read_vcf(make_vcf(["chr1 5 . A T,G . . .", "1 7 . CT C . . .", "1 9 . A <DEL> . . ."]))
    table = lookup_clinvar(data, clinvar)
    assert table[["record_index", "allele_index", "clinvar_id"]].to_numpy().tolist() == [[0, 2, "111"], [1, 1, "333"]]
    assert table.loc[0, "clinvar_significance"] == "Benign"
    assert table.loc[1, "clinvar_significance"] == "Uncertain_significance"  # CTT>CT and CT>C are the same event


def test_annotated_vcf_keeps_the_record(gff: Path, make_vcf: MakeVCF) -> None:
    data = read_vcf(make_vcf(["1 47 . A G 9 PASS DP=3 GT 0/1", "2 5 . A G . . . GT 0/0"], ["S"]))
    lines = annotated_lines(data, annotate_gff3(data, read_gff3(gff), CONFIG))
    fields = lines[-2].split("\t")
    assert fields[7].startswith("DP=3;VS_ANN=1|3_prime_UTR_variant|MODIFIER|G1|ALPHA|T1||,1|non_coding")
    assert "BETA_1" in fields[7]  # characters that would break INFO are replaced
    assert fields[:7] + fields[8:] == data.records[0].fields[:7] + data.records[0].fields[8:]
    assert lines[-1] == data.records[1].to_line()


@pytest.mark.external
@pytest.mark.parametrize("tool", ["snpEff", "vep"])
def test_installed_tools_respond(tool: str) -> None:
    if shutil.which(tool) is None:
        pytest.skip(f"{tool} is not installed")
    from variantscope.external import run_command

    run_command([tool, "-version" if tool == "snpEff" else "--help"], 120)
