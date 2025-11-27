# Computational Ligand Analysis and Classification Platform

## Overview

This project provides a comprehensive computational pipeline for analyzing, clustering, and classifying nuclear receptor ligands. It integrates structural cheminformatics analysis, natural product-likeness scoring, and advanced machine learning techniques (K-Means, DBSCAN, UMAP) to enable drug discovery and chemical classification of bioactive compounds.

---

## Project Objectives

1. **Ligand Data Curation**: Aggregate and preprocess nuclear receptor ligand data from heterogeneous sources (UniProt, PDB)
2. **Molecular Fingerprinting**: Generate MACCS structural descriptors for similarity-based analysis
3. **Clustering Analysis**: Apply multiple clustering algorithms (K-Means, DBSCAN) to identify chemical families
4. **Natural Product-Likeness Scoring**: Evaluate structural similarity to natural products using Ertl-Schuffenhauer methodology
5. **Dimensionality Reduction**: Visualize high-dimensional molecular spaces using PCA, t-SNE, and UMAP

---

## Key Features

### Molecular Fingerprinting
- MACCS (Molecular Fingerprint) computation for standardized chemical structure representation
- Morgan fingerprint generation (radius=2, 2048 bits) for similarity analysis
- Sparse count fingerprints for natural product-likeness assessment

### Clustering Approaches
- **K-Means**: Parameter grid search (k=2-7) with PCA and t-SNE visualization
- **DBSCAN**: Density-based clustering with epsilon and min_points optimization
- **UMAP**: High-dimensional visualization with configurable parameters (n_neighbors, min_dist)

### Natural Product-Likeness Scoring
- Implementation of Ertl-Schuffenhauer NP-likeness algorithm
- Confidence metrics for fragment matching
- Score range normalization (-5 to 5 scale)
- Reference: *Journal of Chemical Information and Modeling*, 48, 68-74 (2008)

### Data Integration
- UniProt nuclear receptor annotations
- PDB ligand-protein mappings
- Chemical classification hierarchies
- Family-level ligand categorization

---

## Directory Structure

```
├── README.md                                          # Project documentation
├── npscorer.py                                        # NP-likeness scoring implementation
├── publicnp.model/                                    # Pre-trained NP-likeness model
│
├── Data Files (Raw & Processed)
│   ├── ligands_clean.csv                              # Cleaned ligand dataset (PDB source)
│   ├── ligands_database.csv                           # Comprehensive ligand database
│   ├── ligands_fingerprints_for_clustering.csv        # MACCS fingerprints for analysis
│   ├── ligands_with_family.csv                        # Ligands annotated with family
│   ├── ligands_with_family_and_chemclass.csv          # Ligands with chemical classification
│   ├── ligands_with_final_chemical_classification.csv # Final classified dataset
│   ├── human_nuclear_receptors_uniprot.csv            # UniProt nuclear receptor data
│   ├── human_nuclear_receptors_uniprot_testing.csv    # Testing subset
│   ├── nuclear_receptors_pdb_map_core.csv             # PDB-UniProt mapping
│   ├── final_filtered_ligands_fingerprints.csv        # QC-filtered fingerprints
│   ├── ligands_maccs_clean.csv                        # MACCS-cleaned ligands
│   └── ligands_test.csv                               # Test dataset
│
├── K-Means Clustering Results
│   ├── cluster_0.csv - cluster_5.csv                  # K=6 clusters
│   ├── cluster_0_full_k3.csv - cluster_2_full_k3.csv # K=3 clusters (full features)
│   ├── cluster_0_full_k3.csv - cluster_4_full_k3.csv # K=6 clusters (full features)
│   ├── clusters_k3_full_table.csv                     # K=3 complete analysis
│   └── clusters_k6_combined.csv                       # K=6 combined results
│
├── UMAP Clustering Results
│   ├── clusters_umap15_01/                            # UMAP(n_neighbors=15, min_dist=0.1)
│   │   ├── ALL_clusters_umap15_01.csv                 # Combined results
│   │   ├── cluster_-1_umap15_01.csv to cluster_9...   # 11 clusters (noise + 10 clusters)
│   │
│   └── clusters_umap50_01/                            # UMAP(n_neighbors=50, min_dist=0.1)
│       ├── ALL_clusters_umap50_01.csv                 # Combined results
│       └── cluster_0_umap50_01.csv to cluster_3...    # 4 clusters
│
├── Analysis & Utilities
│   ├── dbscan_grid_results.csv                        # DBSCAN hyperparameter optimization
│   └── ligands_test.csv                               # Test/validation ligands
│
└── Jupyter Notebooks (Analysis Workflows)
    ├── Clustering_ligands.ipynb                       # K-Means and visualization pipeline
    ├── NP-likeness.ipynb                              # Natural product-likeness analysis
    ├── PDB.ipynb                                      # PDB data integration
    ├── UniProtID2.ipynb                               # UniProt processing (v2)
    ├── UniprotIDs.ipynb                               # UniProt processing (v1)
    └── testingonly.ipynb                              # Development/testing notebook
```

---

## Core Notebooks

### 1. `Clustering_ligands.ipynb`
**Purpose**: K-Means clustering with comprehensive parameter optimization and visualization

**Key Steps**:
- Fingerprint extraction from ligand dataset
- Data standardization (StandardScaler)
- PCA 2D projection for visualization
- Grid search over k values (2-7)
- Multi-algorithm comparison (t-SNE, UMAP)
- Cluster distribution analysis
- Heatmap-based similarity visualization

**Outputs**: Cluster assignments, visualization plots, cluster statistics

### 2. `NP-likeness.ipynb`
**Purpose**: Natural product-likeness scoring and chemical space characterization

**Key Steps**:
- Ligand dataset loading and validation
- SMILES-to-molecule parsing
- Ertl-Schuffenhauer NP-likeness computation
- Confidence score calculation
- Chemical space visualization via UMAP
- NP-likeness score distribution analysis
- Outlier identification

**Outputs**: Scored ligand dataset, distribution plots, chemical space maps

### 3. `PDB.ipynb`
**Purpose**: PDB ligand-protein relationship mapping

**Outputs**: PDB-UniProt correspondence tables, ligand-receptor associations

### 4. `UniprotIDs.ipynb` & `UniProtID2.ipynb`
**Purpose**: UniProt nuclear receptor data retrieval and processing

**Outputs**: Annotated receptor information, family classifications

---

## Installation & Requirements

### Dependencies
```
pandas           # Data manipulation and analysis
scikit-learn     # ML algorithms (K-Means, DBSCAN, PCA, StandardScaler)
RDKit            # Cheminformatics toolkit
matplotlib       # Data visualization
umap-learn       # UMAP dimensionality reduction
numpy            # Numerical computing
pickle           # Model serialization
```

### Setup
```bash
# Install via pip
pip install pandas scikit-learn rdkit matplotlib umap-learn numpy

# Or use conda (recommended for RDKit)
conda install -c conda-forge rdkit scikit-learn umap pandas matplotlib
```

---

## Usage Guide

### 1. Data Preparation
- Place raw ligand data in the working directory
- Ensure CSV files contain required columns: `Ligand_ID`, `Ligand_Name`, `SMILES`, `InChIKey`

### 2. Fingerprint Generation
Run the fingerprinting pipeline to generate MACCS descriptors:
```python
# In Clustering_ligands.ipynb - Cell 1
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem

df = pd.read_csv("ligands_clean.csv")
# Generate MACCS fingerprints and create feature matrix X
```

### 3. Clustering Analysis
Execute K-Means clustering with grid search:
```python
# In Clustering_ligands.ipynb - Cell 2-5
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA

kmeans = KMeans(n_clusters=k, random_state=42, n_init=10)
labels = kmeans.fit_predict(X_scaled)
```

### 4. Natural Product-Likeness Scoring
Compute NP-likeness scores for all ligands:
```python
# In NP-likeness.ipynb - Cell 3
from npscorer import readNPModel, scoreMolWConfidence

fscore = readNPModel()
np_scores = [scoreMolWConfidence(mol, fscore) for mol in molecules]
```

### 5. Dimensionality Reduction & Visualization
Generate UMAP embeddings for chemical space visualization:
```python
# In Clustering_ligands.ipynb - Advanced cells
import umap

reducer = umap.UMAP(n_neighbors=15, min_dist=0.1, random_state=42)
embedding = reducer.fit_transform(X_scaled)
```

---

## Clustering Results Summary

### K-Means (k=3, k=6)
- **k=3**: 3 major chemical families identified
- **k=6**: 6 subclusters with enhanced chemical diversity resolution
- Full feature matrices available in `*_full_k3.csv` and `*_full_k6.csv`

### UMAP-based Clustering
- **UMAP(15, 0.1)**: 11 clusters (including noise) - fine-grained clustering
- **UMAP(50, 0.1)**: 4 clusters - conservative clustering for robust families
- Results in `clusters_umap*/` directories with per-cluster CSVs

### DBSCAN Analysis
- Hyperparameter grid search results in `dbscan_grid_results.csv`
- Optimized epsilon and min_points values identified

---

## Natural Product-Likeness Model

### Algorithm Reference
- **Authors**: Peter Ertl, Silvio Roggo, Ansgar Schuffenhauer (Novartis)
- **Publication**: Journal of Chemical Information and Modeling, 48, 68-74 (2008)
- **Training Data**: ~50,000 natural products + ~1,000,000 ZINC drug-like molecules

### Score Interpretation
- **Score Range**: -5 to 5
- **Positive Scores**: Molecule resembles natural products
- **Negative Scores**: Molecule diverges from NP structural patterns
- **Confidence (0-1)**: Fraction of molecular fragments found in model training set

---

## Methodological Notes

### Data Quality Control
- Removal of duplicates and invalid SMILES
- Standardization of chemical structures
- Handling of missing values in descriptors

### Feature Engineering
- MACCS keys (167 bits) for structural pattern recognition
- Morgan fingerprints (2048 bits) for similarity metrics
- PCA projection to 2D for visualization
- Standardization using StandardScaler (L2 normalization)

### Validation
- Cross-validation of clustering stability
- Silhouette score analysis
- Elbow method for optimal k selection

---

## Computational Requirements

- **Memory**: 2-4 GB (for full dataset with fingerprints)
- **Processing Time**: 
  - K-Means clustering: ~5-10 seconds
  - UMAP reduction: ~30-60 seconds
  - Full NP-likeness scoring: ~2-5 minutes
- **Storage**: ~500 MB for all intermediate results

---

## Output Files

### Primary Outputs
- `ligands_fingerprints_for_clustering.csv`: Fingerprint matrix
- `cluster_*.csv`: Per-cluster ligand assignments (K-Means)
- `ALL_clusters_umap*.csv`: Combined UMAP clustering results
- `ligands_with_np_likeness.csv`: NP-likeness scored ligands

### Metadata & Analytics
- `dbscan_grid_results.csv`: DBSCAN hyperparameter optimization
- `clusters_k*_combined.csv`: Aggregated clustering statistics
- Visualization plots (PNG format) from notebooks

---

## Repository Information

- **Repository**: BioInformatics
- **Owner**: Assylbek15
- **License**: BSD 2-Clause (for NP-likeness model - see `npscorer.py`)
- **Status**: Active development

---

## Citation

If using this pipeline in research, please cite:

```bibtex
@article{ertl2008natural,
  author={Ertl, Peter and Roggo, Silvio and Schuffenhauer, Ansgar},
  title={Natural Product-likeness Score and Its Application for Prioritization of Compound Libraries},
  journal={Journal of Chemical Information and Modeling},
  year={2008},
  volume={48},
  pages={68--74},
  doi={10.1021/ci700286x}
}
```

---

## Future Enhancements

- [ ] Integration with 3D molecular docking
- [ ] Quantitative Structure-Activity Relationship (QSAR) modeling
- [ ] Chemical synthetic accessibility scoring (SynScore)
- [ ] Multi-target virtual screening pipeline
- [ ] Interactive web-based dashboard for cluster exploration
- [ ] Containerization (Docker) for reproducible deployment

---

## Contact & Support

For questions or issues related to this project, please refer to the project repository or contact the project maintainers.

---

**Last Updated**: November 2025
**Project Version**: 1.0
