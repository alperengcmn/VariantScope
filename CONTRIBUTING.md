# Contributing

Bug reports, corrections to the methods and new features are welcome.

## Set up

```bash
python -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"
make check
```

`make check` runs Ruff, mypy and the test suite with coverage, exactly as CI does.

## Rules for scientific code

1. State the denominator of every frequency in the docstring and in `docs/`.
2. Return `None` for undefined values. Never substitute zero.
3. Handle multiallelic sites, haploid calls and missing alleles, or exclude them explicitly and say so in the output.
4. Validate numbers independently: a hand calculation, a closed formula or another tool. Do not copy the program's output into the test.
5. Never drop a record without reporting it.
6. Cite the source of a published method, with a DOI you have checked.
7. Do not describe a prediction as an effect, and make no clinical claims.

## Architecture rules

Analytical modules must not import `cli`, `reporting` or `visualization`. Thresholds belong in
`config.py`; `variantscope/default.yaml` and `config/default.yaml` must stay identical (a test checks this).

## Pull requests

- Keep each pull request to one topic and add tests.
- Update `CHANGELOG.md` and the relevant page in `docs/`.
- Use synthetic data only. Never commit human genotypes.
