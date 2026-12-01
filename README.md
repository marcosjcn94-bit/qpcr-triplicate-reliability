# When qPCR Triplicates Disagree: Does Dropping One Well Improve Accuracy?

What happens when a qPCR triplicate has one discordant well? In this reanalysis of a public MYCN DNA dilution plate, a one-cycle exclusion rule increased absolute error for **88.5% of the 2,726 triplicates it altered at 15 nominal copies**. At 1,500 copies the rule improved **all 1,035 altered triplicates**, each containing the same late-crossing well. The project compares replicate counts, quantifies within-plate error, and traces each concentration back to its source label.

![Paired effects of exclusion and upper-tail error with one, three and six wells](results/triplicates.png)

**Archived software:** [Zenodo v1.0.0 · DOI 10.5281/zenodo.24726623](https://doi.org/10.5281/zenodo.24726623)

## Reproduce locally

From the repository root, use Python 3.12 and uv.

```sh
uv sync --locked
uv run --locked python audit.py
sha256sum -c checksums.sha256
uv run --locked python verify.py
uv run --locked pytest -q
uv run --locked python figure.py
uv run --locked jupyter nbconvert --to notebook --execute study.ipynb --output /tmp/qpcr-executed.ipynb
```

After environment setup, add `--offline` to uv for offline use. The committed input includes the source labels and corrected copy counts. The notebook reruns the audit in a temporary directory.

## Research materials

- [Prespecified protocol](PROTOCOL.md) and [scientific report](REPORT.md)
- [Illustrated explainer](EXPLAINER.md), [input and provenance](data/README.md), and [executable notebook](study.ipynb)
- [Well audit](results/well_audit.csv), [group summaries](results/groups.csv), [paired contrasts](results/paired.csv), and [Poisson reference](results/poisson.csv)
- [Software citation](CITATION.cff) and [MIT license](LICENSE). Author-written reports and figures are [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
