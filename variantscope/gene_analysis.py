"""Gene-level summaries.

A variant that overlaps several genes is counted in each of them, so per-gene counts
do not add up to the number of variants; the summary reports how many are shared.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Sequence

import pandas as pd

from variantscope.annotation import NOT_ANNOTATED, Annotation, consequence_category, most_severe, predicted_impact
from variantscope.classification import SiteClass
from variantscope.models import NON_VARIANT_TYPES, Genotype

IMPACTS = ("HIGH", "MODERATE", "LOW", "MODIFIER", "UNKNOWN")


def consequence_distribution(
    annotations: Sequence[Annotation], classes: Sequence[SiteClass]
) -> dict[str, dict[str, int]]:
    """Count alleles by most severe consequence, plus transcript-level term counts.

    Every ALT allele that represents sequence change is counted exactly once in
    ``alleles_by_category``; alleles without annotation appear as ``Not annotated``.
    """
    terms: dict[tuple[int, int], set[str]] = defaultdict(set)
    raw: Counter[str] = Counter()
    for item in annotations:
        raw.update(item.terms)
        site = classes[item.record_index]
        targets = [item.allele_index] if item.allele_index else range(1, len(site.alleles) + 1)
        for target in targets:
            terms[item.record_index, target].update(item.terms)
    categories: Counter[str] = Counter()
    impacts: Counter[str] = Counter()
    for index, site in enumerate(classes):
        for number, allele in enumerate(site.alleles, start=1):
            if allele.type in NON_VARIANT_TYPES:
                continue
            found = terms.get((index, number), set())
            categories[consequence_category(found)] += 1
            impacts[predicted_impact(found) if found else NOT_ANNOTATED] += 1
    return {
        "alleles_by_category": dict(categories.most_common()),
        "alleles_by_impact": dict(impacts.most_common()),
        "annotation_terms": dict(raw.most_common()),
    }


def gene_table(
    annotations: Sequence[Annotation],
    classes: Sequence[SiteClass],
    sites: pd.DataFrame,
    alleles: pd.DataFrame,
    include_flanking: bool = False,
) -> tuple[pd.DataFrame, dict[str, object]]:
    """One row per gene: site counts, types, consequences, allele frequency and quality.

    Sites are counted once per gene however many transcripts are hit. For each allele
    the most severe consequence *within that gene* is tallied.
    """
    names: dict[str, str] = {}
    hits: dict[str, dict[tuple[int, int], set[str]]] = defaultdict(lambda: defaultdict(set))
    genes_per_site: dict[int, set[str]] = defaultdict(set)
    transcripts: dict[str, set[str]] = defaultdict(set)
    for item in annotations:
        if item.gene_id is None or (item.is_flanking and not include_flanking):
            continue
        names[item.gene_id] = item.gene_name or item.gene_id
        genes_per_site[item.record_index].add(item.gene_id)
        if item.transcript_id:
            transcripts[item.gene_id].add(item.transcript_id)
        site = classes[item.record_index]
        targets = [item.allele_index] if item.allele_index else range(1, len(site.alleles) + 1)
        for allele in targets:
            hits[item.gene_id][item.record_index, allele].update(item.terms)
    frequency = {
        (int(i), int(a)): f for i, a, f in alleles[["record_index", "allele_index", "af"]].itertuples(index=False)
    }
    rows = []
    for gene, members in hits.items():
        indices = sorted({i for i, _ in members})
        types = Counter(classes[i].site_type for i in indices)
        categories = Counter(consequence_category(t) for t in members.values())
        impacts = Counter(predicted_impact(t) for t in members.values())
        af = pd.Series([frequency.get(k) for k in members], dtype="float64").dropna()
        subset = sites.iloc[indices]
        row: dict[str, object] = {
            "gene_id": gene,
            "gene_name": names[gene],
            "n_transcripts_hit": len(transcripts[gene]),
            "n_sites": len(indices),
            "n_alleles": len(members),
            "n_multiallelic_sites": sum(classes[i].multiallelic for i in indices),
            "n_shared_with_other_genes": sum(len(genes_per_site[i]) > 1 for i in indices),
            "site_types": _format(types),
            "consequences": _format(categories),
            "most_severe_term": most_severe(t for terms in members.values() for t in terms),
        }
        row |= {f"n_{impact.lower()}": impacts[impact] for impact in IMPACTS}
        row |= {
            "mean_af": float(af.mean()) if len(af) else None,
            "max_af": float(af.max()) if len(af) else None,
            "mean_qual": _mean(subset["qual"]),
            "mean_depth": _mean(subset["mean_depth"]),
            "mean_missing_rate": _mean(subset["missing_rate"]),
        }
        rows.append(row)
    rows.sort(key=lambda r: (-int(str(r["n_sites"])), str(r["gene_id"])))
    summary: dict[str, object] = {
        "n_genes_with_variants": len(rows),
        "n_sites_in_genes": len(genes_per_site),
        "n_sites_in_multiple_genes": sum(len(g) > 1 for g in genes_per_site.values()),
        "flanking_variants_counted": include_flanking,
    }
    return pd.DataFrame(rows), summary


def sample_gene_counts(
    annotations: Sequence[Annotation],
    classes: Sequence[SiteClass],
    genotypes: Sequence[Sequence[Genotype]],
    samples: Sequence[str],
    include_flanking: bool = False,
) -> pd.DataFrame:
    """Per gene and sample, the number of sites where the sample carries an ALT allele that hits the gene."""
    carriers: dict[str, dict[int, set[int]]] = defaultdict(lambda: defaultdict(set))
    for item in annotations:
        if item.gene_id is None or (item.is_flanking and not include_flanking):
            continue
        targets = (
            {item.allele_index} if item.allele_index else set(range(1, len(classes[item.record_index].alleles) + 1))
        )
        carriers[item.gene_id][item.record_index].update(targets)
    rows = []
    for gene in sorted(carriers):
        counts = [0] * len(samples)
        for index, wanted in carriers[gene].items():
            for i, genotype in enumerate(genotypes[index]):
                counts[i] += any(a in wanted for a in genotype.called)
        rows.append({"gene_id": gene, **dict(zip(samples, counts, strict=True))})
    return pd.DataFrame(rows, columns=["gene_id", *samples])


def _format(counts: Counter[str]) -> str:
    return "; ".join(f"{name}: {n}" for name, n in sorted(counts.items(), key=lambda kv: (-kv[1], kv[0])))


def _mean(series: pd.Series) -> float | None:
    known = pd.to_numeric(series, errors="coerce").dropna()
    return float(known.mean()) if len(known) else None
