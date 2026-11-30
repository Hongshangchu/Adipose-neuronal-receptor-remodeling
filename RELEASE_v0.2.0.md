# v0.2.0 — Initial public analysis release

**Release date:** 2026-11-30  
**Repository:** https://github.com/Hongshangchu/Adipose-neuronal-receptor-remodeling  
**Release tag:** `v0.2.0`  
**License:** MIT  
**Archived DOI:** Not assigned

## Associated manuscript

**Neuronal-signaling receptor programs in human adipose tissue in obesity: donor-resolved single-nucleus transcriptomics and regulatory inference**

This release provides the analysis workflow used for the manuscript, including R and Python scripts, public-data download code, environment specifications, output mapping, and lightweight tests.

## Scope

- Human adipose single-cell/single-nucleus RNA-sequencing reanalysis
- Receptor prioritization in ASPC and adipocyte compartments
- CellOracle candidate regulatory-network inference
- Receptor-associated coexpression modules
- Donor-level pseudobulk disease validation
- Main and supplementary figure generation

CellOracle edges, correlations, and coexpression modules are computational associations and are not presented as direct binding or causal regulation.

## Public data

The workflow downloads processed public GEO data through `scripts/00_download_data.sh`:

- Primary aging dataset: `GSE235529`
- Primary human obesity dataset: `GSE176171`
- Optional supporting datasets: `GSE155960`, `GSE176067`, and the mouse component of `GSE176171`

No controlled-access sequencing reads, participant-level private metadata, RDS objects, h5ad files, or large result archives are included in this release.

## Reproducibility checks

The release was checked with:

```bash
python -m unittest discover -s tests -v
python -m compileall -q scripts/python tests
bash -n scripts/00_download_data.sh
git diff --check
```

The lightweight test suite contains four synthetic-data tests and does not download GEO data or run the full R/CellOracle workflow.

## Citation metadata

Software citation metadata are available in `CITATION.cff`, including the public repository URL, version `0.2.0`, release date, MIT license, and source-study references.

## Release note for GitHub

```text
Initial public release of the reproducible R/Python workflow for donor-resolved analysis of neuronal-signaling receptor programs in human adipose tissue.

This release includes public GEO download scripts, QC and integration workflows, receptor prioritization, CellOracle candidate regulatory-network inference, coexpression analysis, donor-level pseudobulk validation, figure-generation scripts, output documentation, and lightweight synthetic tests.

Large raw matrices, intermediate objects, and result archives are not included; they are generated locally or obtained from their public GEO accessions.
```
