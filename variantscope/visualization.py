"""Publication figures drawn from analysis tables.

Every figure is written as PNG and SVG. A figure whose data are absent is not drawn;
the reason is returned so that reports can state it.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Callable
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.axes import Axes
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.figure import Figure
from matplotlib.ticker import MaxNLocator, PercentFormatter

from variantscope.pipeline import AnalysisResult

INK, MUTED, GRID, AXIS, NEUTRAL = "#191919", "#666666", "#e7e7e7", "#c2c2c2", "#b4b4b4"
# Fixed-order categorical palette, checked for colour-vision-deficiency separation.
BLUE, ORANGE, AQUA, YELLOW, MAGENTA = "#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"
SEQUENTIAL = LinearSegmentedColormap.from_list("vs_blue", ["#f4f8fe", "#9dc8f7", "#257de0", "#0e3d7e"])
IMPACT_COLOURS = {"HIGH": "#0e3d7e", "MODERATE": "#2370cd", "LOW": "#84b9f3", "MODIFIER": NEUTRAL, "UNKNOWN": YELLOW}

STYLE: dict[str, Any] = {
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans"],
    "font.size": 9,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "axes.titlelocation": "left",
    "axes.labelsize": 9,
    "axes.labelcolor": MUTED,
    "axes.edgecolor": AXIS,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.axisbelow": True,
    "grid.color": GRID,
    "grid.linewidth": 0.7,
    "text.color": INK,
    "xtick.color": MUTED,
    "ytick.color": MUTED,
    "legend.frameon": False,
    "legend.fontsize": 8,
    "figure.facecolor": "white",
    "svg.fonttype": "none",
    "svg.hashsalt": "variantscope",
}


@dataclass(frozen=True)
class FigureRecord:
    """A drawn or skipped figure. ``reason`` is set only when it was skipped."""

    id: str
    title: str
    caption: str
    png: str | None = None
    svg: str | None = None
    reason: str | None = None

    def to_dict(self) -> dict[str, Any]:
        """JSON-ready form."""
        return asdict(self)


class NoDataError(Exception):
    """Raised by a plot function when there is nothing to draw."""


def _hbars(ax: Axes, labels: list[str], values: list[int], colour: str | list[str] = BLUE) -> None:
    positions = np.arange(len(labels))
    ax.barh(positions, values, height=0.68, color=colour)
    ax.set_yticks(positions, labels, color=INK)
    ax.invert_yaxis()
    total = sum(values)
    for y, value in zip(positions, values, strict=True):
        ax.annotate(
            f"{value:,} ({value / total:.1%})", (value, y), (4, 0), textcoords="offset points", va="center", fontsize=8
        )
    ax.set_xlim(0, max(values) * 1.22)
    ax.xaxis.set_major_locator(MaxNLocator(5, integer=True))
    ax.grid(axis="x")
    ax.tick_params(length=0)


def _stacked(ax: Axes, labels: list[str], series: dict[str, tuple[np.ndarray, str]]) -> None:
    left = np.zeros(len(labels))
    positions = np.arange(len(labels))
    for name, (values, colour) in series.items():
        if values.sum() > 0:
            ax.barh(
                positions, values, left=left, height=0.78, color=colour, label=name, edgecolor="white", linewidth=0.8
            )
            left = left + values
    ax.set_yticks(positions, labels, color=INK)
    ax.invert_yaxis()
    ax.set_ylim(len(labels) - 0.4, -0.6)
    ax.grid(axis="x")
    ax.tick_params(length=0)


def _legend_below(fig: Figure, ax: Axes, title: str | None = None) -> None:
    handles, labels = ax.get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncols=min(len(labels), 6), title=title)


def _figure(width: float, height: float, columns: int = 1) -> tuple[Figure, Any]:
    return plt.subplots(1, columns, figsize=(width, height), layout="constrained")


def _row_height(n: int, minimum: float = 2.8) -> float:
    return min(max(minimum, 1.3 + 0.24 * n), 18)


def variant_types(result: AnalysisResult) -> Figure:
    counts: dict[str, int] = result.summary["classification"]["site_types"]
    if not counts:
        raise NoDataError("no variants")
    ordered = sorted(counts.items(), key=lambda kv: -kv[1])
    fig, ax = _figure(6.8, _row_height(len(ordered)))
    _hbars(ax, [k.replace("_", " ") for k, _ in ordered], [v for _, v in ordered])
    ax.set(title="Variant classes", xlabel="Sites")
    return fig


def ts_tv(result: AnalysisResult) -> Figure:
    alleles = result.tables["alleles"]
    snps = alleles[alleles["substitution"].notna()]
    if snps.empty:
        raise NoDataError("no unambiguous SNP alleles")
    from variantscope.classification import trim_alleles

    complement = str.maketrans("ACGT", "TGCA")
    counts: Counter[str] = Counter()
    for ref, alt in zip(snps["ref"], snps["alt"], strict=True):
        _, r, a = trim_alleles(ref, alt)
        if r in "AG":
            r, a = r.translate(complement), a.translate(complement)
        counts[f"{r}>{a}"] += 1
    classes = ["C>T", "T>C", "C>A", "C>G", "T>A", "T>G"]
    fig, ax = _figure(6.8, 3.6)
    values = [counts[c] for c in classes]
    ax.bar(classes, values, width=0.66, color=[BLUE] * 2 + [ORANGE] * 4)
    for x, v in enumerate(values):
        ax.annotate(f"{v:,}", (x, v), (0, 3), textcoords="offset points", ha="center", fontsize=8)
    ax.margins(y=0.12)
    summary = result.summary["classification"]
    value = summary["ts_tv_ratio"]
    ax.set(
        title=f"Substitution spectrum: Ts/Tv = {f'{value:.2f}' if value is not None else 'undefined (no transversions)'}",
        xlabel="Substitution (pyrimidine strand)",
        ylabel="SNP alleles",
    )
    for name, colour in (
        (f"Transitions ({summary['transitions']:,})", BLUE),
        (f"Transversions ({summary['transversions']:,})", ORANGE),
    ):
        ax.bar(0, 0, color=colour, label=name)
    ax.legend(loc="upper right")
    ax.grid(axis="y")
    ax.tick_params(length=0)
    ax.yaxis.set_major_locator(MaxNLocator(5, integer=True))
    return fig


def allele_frequency_spectrum(result: AnalysisResult) -> Figure:
    af = result.tables["alleles"]["af"].dropna().astype(float)
    maf = result.tables["variants"].get("maf", pd.Series(dtype=float)).dropna().astype(float)
    if af.empty:
        raise NoDataError("no allele frequencies could be computed")
    fig, axes = _figure(8.4, 3.5, 2)
    axes[0].hist(af, bins=np.linspace(0, 1, 21), color=BLUE, edgecolor="white", linewidth=0.8)
    axes[0].set(title="ALT allele frequency", xlabel="AF = AC / AN", ylabel="ALT alleles", xlim=(0, 1))
    axes[1].hist(maf, bins=np.linspace(0, 0.5, 11), color=BLUE, edgecolor="white", linewidth=0.8)
    axes[1].set(title="Minor allele frequency", xlabel="MAF (biallelic sites only)", ylabel="Sites", xlim=(0, 0.5))
    for ax in axes:
        ax.grid(axis="y")
        ax.yaxis.set_major_locator(MaxNLocator(5, integer=True))
    return fig


def genotype_distribution(result: AnalysisResult) -> Figure:
    samples = result.tables["samples"]
    if samples.empty or not samples["n_genotypes"].sum():
        raise NoDataError("the VCF has no genotypes")
    total = samples["n_genotypes"].to_numpy(dtype=float)

    def share(*names: str) -> np.ndarray:
        return np.asarray(sum(samples[f"n_{n}"].to_numpy(dtype=float) for n in names) / np.maximum(total, 1))

    fig, ax = _figure(7.4, _row_height(len(samples)))
    _stacked(
        ax,
        samples["sample"].tolist(),
        {
            "Homozygous reference": (share("hom_ref"), BLUE),
            "Heterozygous": (share("het"), ORANGE),
            "Homozygous alternate": (share("hom_alt"), AQUA),
            "Haploid reference": (share("haploid_ref"), YELLOW),
            "Haploid alternate": (share("haploid_alt"), MAGENTA),
            "Missing or partial": (share("missing", "partial_missing"), NEUTRAL),
        },
    )
    ax.set(title="Genotype distribution by sample", xlabel="Share of sites", xlim=(0, 1))
    ax.xaxis.set_major_formatter(PercentFormatter(1.0))
    handles, labels = ax.get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncols=3)
    return fig


def sample_burden(result: AnalysisResult) -> Figure:
    samples = result.tables["samples"]
    if samples.empty or not samples["n_genotypes"].sum():
        raise NoDataError("the VCF has no genotypes")
    fig, ax = _figure(7.4, _row_height(len(samples)))
    other = samples[["n_mnp", "n_complex", "n_structural"]].sum(axis=1).to_numpy(dtype=float)
    _stacked(
        ax,
        samples["sample"].tolist(),
        {
            "SNP": (samples["n_snp"].to_numpy(dtype=float), BLUE),
            "Insertion": (samples["n_insertion"].to_numpy(dtype=float), ORANGE),
            "Deletion": (samples["n_deletion"].to_numpy(dtype=float), AQUA),
            "MNP, complex, SV": (other, NEUTRAL),
        },
    )
    ax.set(title="Variant burden by sample", xlabel="Distinct ALT alleles carried")
    _legend_below(fig, ax)
    return fig


def quality_distribution(result: AnalysisResult) -> Figure:
    decisions = result.tables["filter_decisions"]
    known = decisions[decisions["qual"].notna()]
    if known.empty:
        raise NoDataError("every QUAL value is missing")
    fig, ax = _figure(6.8, 3.6)
    passed = known.loc[known["decision"] == "PASSED", "qual"].astype(float)
    rejected = known.loc[known["decision"] == "REJECTED", "qual"].astype(float)
    bins = np.histogram_bin_edges(known["qual"].astype(float), bins=40)
    ax.hist(
        [passed, rejected], bins=bins.tolist(), stacked=True, color=[BLUE, ORANGE], edgecolor="white", linewidth=0.5,
        label=[f"Passed ({len(passed):,})", f"Rejected ({len(rejected):,})"],
    )  # fmt: skip
    threshold = result.summary["filtering"]["parameters"]["min_qual"]
    if threshold is not None:
        ax.axvline(threshold, color=INK, linewidth=1, linestyle="--", label=f"min_qual = {threshold:g}")
    ax.set(title="Variant quality", xlabel="QUAL (Phred-scaled)", ylabel="Sites")
    ax.legend(loc="upper right")
    ax.grid(axis="y")
    ax.yaxis.set_major_locator(MaxNLocator(5, integer=True))
    return fig


def missingness_heatmap(result: AnalysisResult) -> Figure:
    frame = result.tables.get("missingness", pd.DataFrame())
    if frame.empty:
        raise NoDataError("the VCF has no genotypes")
    matrix = frame.drop(columns="sample")
    n_sites = int(str(matrix.columns[-1]).split("-")[1])
    per_block = n_sites / matrix.shape[1]
    fig, ax = _figure(8.4, _row_height(len(frame)))
    sns.heatmap(
        matrix.to_numpy(dtype=float), ax=ax, cmap=SEQUENTIAL, vmin=0, vmax=1, xticklabels=False,
        yticklabels=frame["sample"].tolist(), rasterized=True,
        cbar_kws={"label": "Fraction not fully called", "shrink": 0.7},
    )  # fmt: skip
    ax.tick_params(axis="y", length=0, labelcolor=INK, rotation=0)
    unit = "one site per column" if per_block == 1 else f"about {per_block:.1f} consecutive sites per column"
    ax.set(title="Missing genotypes", xlabel=f"{n_sites:,} sites in file order ({unit})")
    return fig


def gene_distribution(result: AnalysisResult) -> Figure:
    genes = result.tables.get("genes", pd.DataFrame())
    if genes.empty:
        raise NoDataError("no gene annotation is available")
    top = genes.sort_values(["n_alleles", "gene_id"], ascending=[False, True]).head(20)
    fig, ax = _figure(7.4, _row_height(len(top)))
    names = [n if n == i else f"{n} ({i})" for n, i in zip(top["gene_name"], top["gene_id"], strict=True)]
    series = {k.capitalize(): (top[f"n_{k.lower()}"].to_numpy(dtype=float), c) for k, c in IMPACT_COLOURS.items()}
    _stacked(ax, names, series)
    shown = f"top {len(top)} of {len(genes)} genes" if len(genes) > len(top) else f"{len(genes)} genes"
    ax.set(title=f"Variant alleles per gene ({shown})", xlabel="ALT alleles overlapping the gene")
    ax.xaxis.set_major_locator(MaxNLocator(6, integer=True))
    _legend_below(fig, ax, "Predicted impact")
    return fig


def consequence_distribution(result: AnalysisResult) -> Figure:
    counts: dict[str, int] = result.summary["annotation"].get("alleles_by_category", {})
    if not counts or set(counts) == {"Not annotated"}:
        raise NoDataError("no functional annotation is available")
    fig, ax = _figure(7.2, _row_height(len(counts)))
    colours = [NEUTRAL if name == "Not annotated" else BLUE for name in counts]
    _hbars(ax, list(counts), list(counts.values()), colours)
    kind = (
        "Predicted consequence"
        if result.summary["annotation"]["kind"] == "consequence"
        else "Position relative to genes"
    )
    ax.set(title=f"{kind} (most severe per allele)", xlabel="ALT alleles")
    return fig


def multiallelic_summary(result: AnalysisResult) -> Figure:
    summary = result.summary["classification"]
    counts: dict[str, int] = summary["alt_alleles_per_site"]
    if not counts:
        raise NoDataError("no variants")
    fig, axes = _figure(8.4, 3.4, 2)
    axes[0].bar(list(counts), list(counts.values()), width=0.6, color=BLUE)
    for x, v in enumerate(counts.values()):
        axes[0].annotate(f"{v:,}", (x, v), (0, 3), textcoords="offset points", ha="center", fontsize=8)
    axes[0].margins(y=0.12)
    axes[0].set(title="ALT alleles per site", xlabel="Number of ALT alleles", ylabel="Sites")
    axes[0].grid(axis="y")
    axes[0].tick_params(length=0)
    axes[0].yaxis.set_major_locator(MaxNLocator(5, integer=True))
    sites = result.tables["variants"]
    index = sites.loc[sites["multiallelic"], "record_index"]
    alleles = result.tables["alleles"]
    grouped = alleles[alleles["record_index"].isin(index)].groupby("record_index")["type"]
    combos = Counter(" + ".join(sorted(t.replace("_", " ") for t in kinds)) for _, kinds in grouped)
    if combos:
        top = combos.most_common(8)
        _hbars(axes[1], [k for k, _ in top], [v for _, v in top])
        axes[1].set_xlim(0, top[0][1] * 1.45)
        axes[1].set(title="Allele combinations", xlabel="Multiallelic sites")
    else:
        axes[1].axis("off")
        axes[1].text(0.5, 0.5, "No multiallelic sites", ha="center", va="center", color=MUTED)
    return fig


def population_frequencies(result: AnalysisResult) -> Figure:
    fst = result.tables.get("population_fst", pd.DataFrame())
    sites = result.tables.get("population_sites", pd.DataFrame())
    if fst.empty or sites.empty:
        raise NoDataError("fewer than two sufficiently large populations were defined")
    pair = fst.iloc[0]
    a, b = pair["population_1"], pair["population_2"]
    data = sites[(sites["population_1"] == a) & (sites["population_2"] == b)]
    fig, ax = _figure(5.0, 4.8)
    ax.plot([0, 1], [0, 1], color=AXIS, linewidth=1)
    ax.scatter(data["af_1"], data["af_2"], s=22, color=BLUE, alpha=0.45, linewidths=0)
    value = pair["fst_hudson"]
    label = f"Hudson FST = {value:.3f}" if value is not None and pd.notna(value) else "FST not reported"
    ax.set(
        title=f"Allele frequencies: {label}", xlabel=f"ALT AF in {a}", ylabel=f"ALT AF in {b}",
        xlim=(-0.02, 1.02), ylim=(-0.02, 1.02), aspect="equal",
    )  # fmt: skip
    ax.grid()
    return fig


FIGURES: list[tuple[str, str, str, Callable[[AnalysisResult], Figure]]] = [
    ("01_variant_types", "SNP and indel distribution",
     "Sites per variant class. 'Mixed' sites carry ALT alleles of different classes.", variant_types),
    ("02_ts_tv", "Transition/transversion ratio",
     "SNP alleles by substitution, complementary changes combined. Multiallelic SNP alleles are counted individually.", ts_tv),
    ("03_allele_frequency_spectrum", "Allele frequency spectrum",
     "Left: frequency of every ALT allele. Right: minor allele frequency, defined for biallelic sites only.", allele_frequency_spectrum),
    ("04_genotype_distribution", "Genotype distribution",
     "Genotype classes per sample as a share of all sites.", genotype_distribution),
    ("05_sample_burden", "Sample-level variant burden",
     "Distinct ALT alleles carried by each sample, counted once per site regardless of dosage.", sample_burden),
    ("06_quality_distribution", "Variant quality distribution",
     "QUAL of all input sites, by filtering outcome. Rejection may be due to filters other than QUAL.", quality_distribution),
    ("07_missingness_heatmap", "Missingness heatmap",
     "Genotypes that are not fully called, after genotype-level filtering.", missingness_heatmap),
    ("08_gene_distribution", "Gene-level variant distribution",
     "ALT alleles per gene by predicted impact. An allele in several genes is counted in each.", gene_distribution),
    ("09_consequence_distribution", "Functional consequence distribution",
     "Each ALT allele is counted once, by its most severe annotation. These are computational predictions.", consequence_distribution),
    ("10_multiallelic_summary", "Multiallelic site summary",
     "Number of ALT alleles per site, and the allele classes that co-occur at multiallelic sites.", multiallelic_summary),
    ("11_population_frequencies", "Population allele frequencies",
     "ALT allele frequency in the first pair of user-defined populations, biallelic autosomal sites.", population_frequencies),
]  # fmt: skip


def create_figures(result: AnalysisResult, folder: Path, dpi: int = 300) -> list[FigureRecord]:
    """Draw every figure for which data exist and record why others were skipped."""
    folder.mkdir(parents=True, exist_ok=True)
    records = []
    with plt.rc_context(STYLE):  # type: ignore[arg-type]
        for name, title, caption, draw in FIGURES:
            try:
                fig = draw(result)
            except NoDataError as why:
                records.append(FigureRecord(name, title, caption, reason=str(why)))
                continue
            fig.savefig(folder / f"{name}.png", dpi=dpi, metadata={"Software": None})
            fig.savefig(folder / f"{name}.svg", metadata={"Date": None})
            plt.close(fig)
            records.append(FigureRecord(name, title, caption, f"{folder.name}/{name}.png", f"{folder.name}/{name}.svg"))
    return records
