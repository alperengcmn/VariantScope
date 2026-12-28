{% macro table(t, note="Nothing to report.") %}
{% if t.rows %}
| {% for c in t.columns %}{{ c.replace("_", " ") | cell }} | {% endfor %}

|{% for c in t.columns %} --- |{% endfor %}

{% for r in t.rows %}
| {% for v in r %}{{ v | cell }} | {% endfor %}

{% endfor %}
{% if t.shown < t.total %}

*Showing {{ t.shown }} of {{ t.total }} rows; the TSV file has all of them.*
{% endif %}
{% else %}
*{{ note }}*
{% endif %}
{% endmacro %}
{% macro figure(prefix) %}
{% for f in figures if f.id.startswith(prefix) %}

{% if f.png %}
![{{ f.title }}]({{ f.png }})

*{{ f.title }}. {{ f.caption }}*
{% else %}
*Figure not drawn ({{ f.title }}): {{ f.reason }}.*
{% endif %}
{% endfor %}
{% endmacro %}
# {{ title }}

VariantScope {{ s.analysis.version }}, {{ s.analysis.timestamp_utc }}, input `{{ s.dataset.input_file }}`

> {{ disclaimer }}

## Executive summary

{% for k, v in key_figures %}
- **{{ k }}:** {{ v }}
{% endfor %}
{% for n in s.notes %}

{{ n }}
{% endfor %}

## Methods

{% for name, text in methods %}
**{{ name }}.** {{ text | cell }}

{% endfor %}
Active filter parameters:

{{ table(tables.filter_parameters) }}

## Results

### Input and validation

{{ s.validation.n_records | num }} records interpreted, {{ s.validation.n_malformed | num }} excluded as malformed, {{ s.dataset.n_samples }} samples. Reference named in the header: {{ s.dataset.reference_declared_in_header or "none" }}. Assembly on contig lines: {{ s.dataset.assemblies_declared_on_contigs | join(", ") or "none" }}. Reference FASTA: {{ s.dataset.reference_fasta or "none; REF alleles were not verified" }}.

{{ table(tables.validation_counts, "No findings.") }}

### Quality filtering

{{ s.filtering.n_passed | num }} of {{ s.filtering.n_input | num }} sites passed. {{ s.filtering.masked_genotypes.total | num }} genotypes were set to missing. Samples removed: {{ s.filtering.dropped_samples | join(", ") or "none" }}.

{{ table(tables.filters, "No site was rejected.") }}

{{ table(tables.quality) }}
{{ figure("06") }}

### Variant classification

{{ table(tables.site_types) }}

Transitions: {{ s.classification.transitions | num }}. Transversions: {{ s.classification.transversions | num }}. Ts/Tv: {{ s.classification.ts_tv_ratio | num(2) }}. Multiallelic sites: {{ s.classification.n_multiallelic_sites | num }}.
{{ figure("01") }}{{ figure("02") }}{{ figure("10") }}

### Allele frequency

{{ table(tables.frequency, "No allele frequency could be computed.") }}
{{ figure("03") }}

### Genotypes

{{ table(tables.genotypes) }}
{{ figure("04") }}{{ figure("07") }}

### Samples

{{ table(tables.samples, "The file has no samples.") }}
{{ figure("05") }}

### Functional annotation

{% if s.annotation.available %}
Source: {{ s.annotation.source }}. Evidence: {{ s.annotation.evidence }}.

{{ table(tables.consequences) }}
{% else %}
No annotation source was available.
{% endif %}
{{ figure("09") }}

### Genes

{{ table(tables.genes, "No gene-level annotation.") }}
{{ figure("08") }}

### Populations

{{ table(tables.populations, "No populations were compared.") }}

{% if tables.fst.rows %}
{{ table(tables.fst) }}
{% endif %}
{% for n in s.population.notes %}

{{ n }}
{% endfor %}
{{ figure("11") }}

## Interpretation

{% for i in interpretation %}
- {{ i | cell }}
{% endfor %}

## Limitations

{% for i in limitations %}
- {{ i }}
{% endfor %}

## Reproducibility

{{ table(tables.files) }}

Python {{ s.analysis.python }} on {{ s.analysis.platform }}. The complete configuration is stored in `results.json`.

## References

{% for r in references %}
{{ loop.index }}. {{ r }}
{% endfor %}
