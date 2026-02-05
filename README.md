# Kidney CKD Single-Cell and Spatial Transcriptomics Analysis

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

Exploratory analysis of kidney cell states and fibrotic microenvironment in chronic kidney disease (CKD).

## Disclaimer

**This project is for educational and practice purposes only.**

- This is a learning exercise to practice single-cell and spatial transcriptomics analysis techniques
- Results are exploratory and have **not been validated** for research or clinical use
- This is **not** a production-ready pipeline and should not be used for medical decisions
- All methods are based on published literature but implementations may be simplified
- No warranties are provided regarding accuracy, completeness, or fitness for any purpose

**For actual research applications**, please refer to the original publications and validated pipelines from Lake et al. and Abedini et al.

## Overview

This repository contains an **exploratory computational pipeline** for practicing single-cell and spatial transcriptomics analysis using publicly available human kidney data. The analysis demonstrates key concepts from Lake et al. and Abedini et al., focusing on injury state scoring and fibrotic microenvironment (FME) identification.

**Note:** This is a partial implementation for learning purposes. Some analyses are simplified or use subset data.

## Key References

### Primary Publications

1. **Lake, B.B., et al.** (2023). An atlas of healthy and injured cell states and niches in the human kidney. *Nature*, 619, 585-594. [https://doi.org/10.1038/s41586-023-05769-3](https://doi.org/10.1038/s41586-023-05769-3)

2. **Abedini, A., et al.** (2024). Spatially resolved human kidney multi-omics single cell atlas highlights the key role of the fibrotic microenvironment in kidney disease progression. *Nature Genetics*. [https://doi.org/10.1038/s41588-024-01985-z](https://doi.org/10.1038/s41588-024-01985-z)

### Data Sources

- **Single-cell data**: CellxGene - [Lake et al. kidney atlas](https://cellxgene.cziscience.com/collections/9b02383a-9358-4f0f-9795-a891ec523b44)
- **Spatial data**: GEO [GSE183456](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE183456) - 23 Visium samples

## Repository Structure

```
kidney-fibrosis-atlas/
├── notebooks/
│   ├── 01_single_cell_analysis.ipynb    # scRNA-seq pipeline
│   ├── 02_spatial_analysis.ipynb        # Spatial transcriptomics
│   └── 03_ml_classifier.ipynb           # ML target discovery
├── config/
│   └── config.yaml                       # Analysis parameters
├── data/                                 # Data directory (see below)
│   ├── raw/                              # Downloaded data
│   └── processed/                        # Analysis outputs
├── results/
│   ├── figures/                          # Generated plots
│   └── tables/                           # DEG lists, metrics
├── environment/
│   └── conda.yml                         # Conda environment
├── requirements.txt                      # Pip dependencies
└── README.md                             # This file
```

## Quick Start

### 1. Clone Repository

```bash
git clone https://github.com/YOUR_USERNAME/kidney-fibrosis-atlas.git
cd kidney-fibrosis-atlas
```

### 2. Setup Environment

**Option A: Pip (Recommended)**
```bash
python -m venv .venv
source .venv/bin/activate  # Linux/Mac
# .venv\Scripts\activate   # Windows

pip install -r requirements.txt
python -m ipykernel install --user --name kidney_analysis
```

**Option B: Conda**
```bash
conda env create -f environment/conda.yml
conda activate kidney_sc_spatial
```

### 3. Download Data

**Single-cell data** (downloads automatically in notebook 01):
```
https://datasets.cellxgene.cziscience.com/d141dc30-b521-4659-8349-b48bb0ed64bf.h5ad
```
Save to: `data/raw/lake_sc.h5ad`

**Spatial data** (GSE183456):
```bash
# Download from GEO and extract to data/raw/GSE183456/
# 23 tar.gz files containing Visium SpaceRanger outputs
```

### 4. Run Analysis

```bash
jupyter lab

# Run notebooks in order:
# 1. 01_single_cell_analysis.ipynb (~30-45 min)
# 2. 02_spatial_analysis.ipynb (~15-20 min)
# 3. 03_ml_classifier.ipynb (~5-10 min)
```

## Analysis Pipeline

### Notebook 01: Single-Cell Analysis

**Objective**: Replicate Lake et al. cell type annotation and injury state scoring.

**Key Steps**:
1. Quality control filtering (min genes, min counts, max MT%)
2. Normalization and highly variable gene selection
3. PCA, UMAP embedding, Leiden clustering
4. Injury state scoring using gene modules:
   - Maladaptive: HAVCR1, VCAM1, LCN2, IGFBP7, CHI3L1
   - Adaptive: SLC34A1, SLC5A2, MIOX, LRP2
   - ECM remodeling: COL1A1, COL3A1, FN1, TIMP1, MMP2
5. Differential expression (CKD vs healthy within PT cells)
6. Fibrosis axis correlation analysis

**Statistical Methods**:
- Wilcoxon rank-sum test for differential expression
- Benjamini-Hochberg FDR correction
- Pearson correlation for fibrosis axis
- Per-condition stratification

### Notebook 02: Spatial Analysis

**Objective**: Identify fibrotic microenvironment (FME) regions in tissue.

**Key Steps**:
1. Load and concatenate 23 Visium samples
2. Spatial quality control
3. Build spatial neighbor graph (per-sample Delaunay triangulation)
4. Score injury and ECM modules per spot
5. FME identification: top 25% injury AND top 25% ECM
6. Characterize FME marker enrichment

**FME Definition** (Abedini et al.):
- Regions where injured PT cells co-localize with ECM-producing fibroblasts
- Represents the "niche" driving fibrosis progression
- Therapeutic target: disrupt injury→ECM crosstalk

### Notebook 03: ML Classifier

**Objective**: Identify minimal gene signature for therapeutic target prioritization.

**Key Steps**:
1. Subset to proximal tubule (PT) cells
2. Feature selection: injury, ECM, fibrosis, PT markers
3. Patient-stratified cross-validation (Leave-One-Patient-Out)
4. L2-regularized logistic regression
5. Feature importance extraction

**Why Patient-Stratified CV?**
- Prevents data leakage from patient batch effects
- Estimates true generalization to new patients
- Critical for therapeutic development

## Key Gene Modules

| Module | Genes | Biological Role |
|--------|-------|-----------------|
| Maladaptive Injury | HAVCR1, VCAM1, LCN2, IGFBP7, CHI3L1 | Failed repair, senescence |
| Adaptive Repair | SLC34A1, SLC5A2, MIOX, LRP2 | Normal PT function |
| ECM Remodeling | COL1A1, COL3A1, FN1, TIMP1, MMP2, LOXL2 | Fibrosis progression |
| Fibrosis Signaling | TGFB1, TGFB2, ACTA2, CTGF | Pathway activation |

## Expected Results

### Single-Cell Analysis
- **Cells**: ~107,000 total, ~12,000 PT cells
- **Cell types**: PT, fibroblasts, immune, endothelial, collecting duct
- **Top DEGs (CKD vs healthy PT)**: HAVCR1, VCAM1, LCN2 upregulated
- **Fibrosis axis**: Strong positive correlation in CKD (r>0.8), absent in healthy

### Spatial Analysis
- **Spots**: ~60,000-80,000 across 23 samples
- **FME coverage**: 15-25% of tissue
- **FME enrichment**: 2-4x higher injury/ECM markers

### ML Classifier
- **ROC-AUC**: 0.75-0.85 (patient-stratified)
- **Top features**: HAVCR1, injury_score, COL1A1, FN1, VCAM1

## Configuration

Edit `config/config.yaml` to modify:
- QC thresholds (min_genes, min_counts, max_pct_mt)
- File paths
- Random seed
- Schema column mappings

## Requirements

- Python 3.9+
- scanpy >= 1.9.0
- squidpy >= 1.2.0
- scikit-learn >= 1.0.0
- See `requirements.txt` for complete list

## Citation

If you use this code, please cite:

```bibtex
@article{lake2023atlas,
  title={An atlas of healthy and injured cell states and niches in the human kidney},
  author={Lake, Blue B and others},
  journal={Nature},
  volume={619},
  pages={585--594},
  year={2023},
  publisher={Nature Publishing Group}
}

@article{abedini2024spatially,
  title={Spatially resolved human kidney multi-omics single cell atlas highlights the key role of the fibrotic microenvironment in kidney disease progression},
  author={Abedini, Amin and others},
  journal={Nature Genetics},
  year={2024},
  publisher={Nature Publishing Group}
}
```

## License

This project is licensed under the MIT License - see the LICENSE file for details.

**THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND.** This code is for educational purposes only and is not intended for clinical or diagnostic use.

## Acknowledgments

- Kidney Precision Medicine Project (KPMP) for data generation
- CellxGene for data hosting
- Lake et al. and Abedini et al. for foundational methods and concepts

## Contact

This is a personal practice project. For questions, please open an issue on GitHub.
