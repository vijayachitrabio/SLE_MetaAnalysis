# SLE Meta-Analysis: European Ancestry



This repository contains the complete, enhanced analytical pipeline for a genome-wide association (GWAS) meta-analysis of **Systemic Lupus Erythematosus (SLE)** across the European continent. Our study leverages a robust validation strategy to identify stable, high-confidence genetic risk factors for autoimmune disease.
<div align="center">
 <img width="6000" height="4725" alt="image" src="https://github.com/user-attachments/assets/7b6622a9-dd02-4875-8bcf-3dc8f78de169" />


</div>

---

## 1. Study Highlights

- **46 Independent Susceptibility Loci**: Identified via IVW Meta-Analysis ($P < 5 \times 10^{-8}$).
- **Putative Novel Signals**: Associations annotated against the EBI GWAS Catalog to distinguish previously reported from putatively novel loci.
- **LAVA Prioritization and Colocalization**: LAVA identified 14 candidate index variants across 12 high-confidence regions; nine index variants form the primary prioritized set. Bayesian **COLOC** used complete nominal eQTL summary statistics (GTEx v8 whole blood and spleen, via the eQTL Catalogue; 3,008 gene-tissue tests, 35 with PP4 > 0.80 across 14 loci).
- **Discovery Power**: Meta-analysis of FinnGen and Bentham et al.: 8,417 SLE cases and 354,277 controls.
- **chr6p21.3/MHC (rs389884)**: the strongest association. Four genes show colocalization support (LINC00243 and CLIC1 in whole blood; C4A and CCHCR1 in spleen). Because of the extended LD of the region, no single effector gene is assigned; the variant was unavailable in the Spanish replication cohort and no suitable proxy was identified, so it is an emerging candidate for functional validation, not a replicated or validated signal.

---

## 2. Analytical Pipeline (26 Modular Steps)
<div align="center">
  <img src="assets/Supplementary_Figure_1.png" width="900" alt="Analytical Pipeline">
</div>



The repository provides a robust, end-to-end bioinformatics pipeline implemented in R:

| Module | Scripts | Core Functionality |
| :--- | :--- | :--- |
| **Discovery** | `step1` | IVW Fixed-Effects Meta-Analysis (Bentham + FinnGen). |
| **Validation** | `step2` | Spanish-only cohort replication (N=3,752) & improvements. |
| **Annotation** | `step3-4` | Functional annotation and genomic mapping (GRCh38). |
| **Visuals** | `step5`, `step14-15` | Manhattan, QQ, Forest, and Top Loci Labeled plots. |
| **Enrichment** | `step6`, `step10` | fgsea, Reactome, and ImmuneSigDB pathway profiling. |
| **Sensitivity** | `step8` | Random vs. Fixed effects and HLA-region distance enhancements. |
| **eQTL Mapping** | `step9`, `step13` | BioMart-integrated multi-tissue expression profiling (GTEx API). |
| **Causality** | `step22-24` | **LAVA** heritability and **COLOC** causal mapping (GTEx v8 whole blood and spleen, full nominal summary statistics via the eQTL Catalogue). |
| **Pleiotropy** | `step26-27`, `run_lava_crosstrait_bivar` | EBI GWAS Catalog map and LAVA cross-trait genetic correlation. |
| **Regulatory** | `step28-29` | Roadmap Epigenomics immune-cell enhancer/promoter chromatin overlap. |

---

*Note on Provenance: The colocalization analysis was rebuilt during revision using complete nominal eQTL summary statistics; an earlier table-building script (`fix_tables.R`) used placeholder values and has been removed. The current pipeline is `prepare_coloc_inputs.py` → `run_coloc_abf.R`.*

---

## 3. Colocalization at the chr6p21.3/MHC Locus (rs389884)

Colocalization (coloc.abf, PP4 > 0.80) used complete nominal eQTL summary statistics for GTEx v8 whole blood (n = 670) and spleen (n = 227) from the eQTL Catalogue, testing all genes within ±250 kb of each lead variant.

| Gene | Tissue | PP4 |
| :--- | :--- | :--- |
| LINC00243 | Whole blood | 0.974 |
| CLIC1 | Whole blood | 0.932 |
| C4A | Spleen | 0.962 |
| CCHCR1 | Spleen | 0.932 |

CLIC1 does not colocalize in spleen (PP4 = 0.159). Four genes show comparable support in a region of extended LD, so no single effector gene is assigned. SuSiE fine-mapping identified ten credible sets at this locus, with rs693906 reaching the highest posterior inclusion probability (PIP > 0.999) compared with PIP = 0.231 for rs389884.

Across the genome, loci with convergent LAVA and colocalization support are rs389884 and rs34208825 (XKR6 region). Colocalization support was not observed at STAT4, ITGAM, IRF8, CLEC16A, FCGR2A or IRF5; these loci are retained on the basis of LAVA local genetic architecture and other supporting evidence.

---

## 4. Results Overview

### Prioritized Loci and Therapeutic Annotation
Therapeutic annotation is hypothesis-generating (Open Targets Platform and literature curation; see the manuscript, Table 4). Established interferon and JAK–STAT pathway loci are distinguished from emerging candidates.

| RSID | Locus | Evidence in this study |
| :--- | :--- | :--- |
| **rs389884** | chr6p21.3/MHC region | LAVA and colocalization support; not replicated (variant unavailable in the Spanish cohort); emerging candidate regulatory signal, not a validated therapeutic target |
| **rs4853458** | STAT4 | LAVA-prioritized (P = 4.08e-72, rho = 0.77); JAK–STAT pathway |
| **rs34572943** | ITGAM | LAVA-prioritized (P = 2.69e-51, rho = 0.71); replicated in the Spanish cohort (P = 5.84e-12) |
| **rs10912578** | TNFSF4 region | LAVA-prioritized (P = 1.75e-13, rho = 0.68); nominal replication (P = 0.024) |

### Cross-Trait Shared Genetic Architecture
Using local genetic correlation modeling (LAVA), we found shared local genetic architecture. Of 55 evaluable locus-trait tests (the chr6p21.3/MHC block excluded because of unstable estimates), **38** remained significant after FDR correction (15 with Rheumatoid Arthritis, 9 with Systemic Sclerosis, 14 with Sjögren's Syndrome). The comparator GWAS share FinnGen controls with the discovery meta-analysis, so sample overlap may bias local correlations upward: in a sensitivity analysis using Bentham et al. alone, estimates were attenuated (mean rho 0.501 to 0.244) and 13 locus-trait pairs, including STAT4 with all three traits, remained significant. The qualitative finding is robust, but magnitudes from the full-discovery analysis are upper bounds. Conditional (partial) LAVA analysis was exploratory and underpowered; no estimate survived FDR correction.

| Locus | Gene | Secondary Trait | Genetic Correlation (Rho) | 95% CI | P-value |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **1p/q** | ***RSBN1*** | Rheumatoid Arthritis | 0.905 | [0.75, 1.00] | 4.21e-21 |
| **2p/q** | ***STAT4*** | Rheumatoid Arthritis | 0.734 | [0.58, 0.91] | 1.92e-15 |
| **2p/q** | ***STAT4*** | Systemic Sclerosis | 0.727 | [0.45, 1.00] | 1.01e-06 |
| **2p/q** | ***STAT4*** | Sjögren's Syndrome | 0.584 | [0.43, 0.75] | 7.04e-11 |
| **1p/q** | ***TNFSF4***| Rheumatoid Arthritis | 0.696 | [0.46, 0.98] | 2.45e-07 |
| **5p/q** | ***PTTG1*** | Sjögren's Syndrome | 0.849 | [0.42, 1.00] | 2.83e-04 |

### Epigenetic Regulatory Context
To provide regulatory context, we mapped non-MHC SLE lead variants against active immune enhancer and promoter chromatin states (15-state core models) derived from the Roadmap Epigenomics project. 

In this exploratory, descriptive analysis, 15 of 45 non-MHC lead variants (33.3%) overlapped an active immune enhancer or promoter state (TssA, TssAFlnk, EnhG, Enh) directly, and 34 of 45 (75.6%) did so within a ±10 kb window, across primary PBMCs, B cells, T cells and monocytes. This is regulatory context, not a formal histone-mark enrichment analysis.

<div align="center">
  <img src="assets/Supplementary_Figure_Epigenetic.png" width="700" alt="Epigenetic Overlap Figure">
</div>

---



---

## 4. Usage and Execution

### Option A: Using Docker (Recommended for Reproducibility)
We provide a complete Docker container configured with the exact R (`rocker/tidyverse`) and Python environment needed to run the entire pipeline seamlessly without package conflicts. All required dependencies listed in `requirements.txt` and the Dockerfile are pre-installed.

```bash
# Build and start the container as a background daemon
docker-compose up -d

# Enter the container's interactive shell
docker exec -it sle-gwas-pipeline /bin/bash

# Once inside the container, execute scripts sequentially from the root
Rscript scripts/step1_meta_discovery.R
```

### Option B: Local Setup
#### Prerequisites
- **R version** ≥ 4.3.0
- **Python version** ≥ 3.11
- **R Packages**: `data.table`, `dplyr`, `ggplot2`, `coloc`, `LAVA`, `httr`, `jsonlite`, `gwasrapidd`, `gprofiler2`.
- **Python Packages**: Listed in `requirements.txt`.

#### Running the Pipeline Locally
Scripts are strictly ordered and should be executed from the project root:
```bash
Rscript scripts/step1_meta_discovery.R
...
Rscript scripts/step26_phewas_lookup.R
```

Optional publication figure helpers can then be run separately:

```bash
python3 scripts/create_supplementary_pipeline_figure.py
Rscript scripts/create_replication_concordance_figure.R
Rscript scripts/create_replication_forest_top7.R
```

---

## 5. Data Availability
Input summary statistics are sourced from public repositories:
- **Bentham et al. (2015)**: [GCST003156](https://www.ebi.ac.uk/gwas/studies/GCST003156)
- **FinnGen R12 (2025)**: [M13_SLE](https://www.finngen.fi/en/access_results)
- **Julia et al. (2018)**: Spanish-only replication cohort.

---
*Last updated: November 2026*  
*GitHub Repository: [vijayachitrabio/SLE_MetaAnalysis](https://github.com/vijayachitrabio/SLE_MetaAnalysis)*  
*Maintained by: [vijayachitra Modhukur](https://github.com/vijayachitrachitrabio)*
