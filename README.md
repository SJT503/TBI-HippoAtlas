# TBI-HippoAtlas (v1.0 · GSE333879)

**Live Interactive Portal:** https://sjt503.github.io/TBI-HippoAtlas/

**TBI-HippoAtlas** is an open, zero-backend interactive single-nucleus and human-translational reference atlas of the adult mouse hippocampus during the chronic phase (30 days post-injury) after controlled cortical impact (CCI) traumatic brain injury.

## Key Highlights
- **35,047 quality-controlled hippocampal nuclei** across 7 major lineages (`Excitatory`, `Oligodendrocytes`, `Inhibitory`, `Microglia`, `Astrocytes`, `OPCs`, and `Vascular/Mural`), retaining **65.3% intact adult neurons** (`CA3`, `DG`, `CA1`, `CA2`, and `Inhibitory`).
- **Complete 32,285-gene lookup** (`27,371` detected features with `pct_detected > 0`; `16,458` 1:1 conserved human HGNC orthologs) with cross-platform external validation against **Hipposeq** (`GSE74985`).
- **Translational Biomarker & Druggable Genome Browser** profiling the chronic transcriptional origin of 12 evidence-graded TBI biomarkers and **220** high-specificity hippocampal lineage markers annotated against **Open Targets Platform v26.09**.
- **snRNA-seq QC & Viral-CRISPR Capture Workbench** providing continuous `500–3,000 UMI` lineage-retention curves and `516,564,586`-read `3'` capture benchmarks.

## Offline Local Execution
```bash
python -m http.server 8765
# Open http://localhost:8765 in any modern WebGL browser
```

## Data & Archival Accessions
- **NCBI GEO:** `GSE333879` (`PRJNA1473151`; `SRX33691010–SRX33691012`)
- **Analysis Pipeline & Offline Archive:** `https://doi.org/10.5281/zenodo.20508985` (`https://github.com/SJT503/TBI_hippocampus_snRNAseq_descriptor`)
- **License:** Code MIT; Data & JSON bundles CC0 1.0 Universal. Drug & tractability annotations derived from Open Targets Platform v26.09 (CC0).
