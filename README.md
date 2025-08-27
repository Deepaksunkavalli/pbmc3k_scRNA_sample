# PBMC3k Single‑Cell RNA‑seq Analysis (Sampled Subset)

This repository demonstrates a lightweight analysis of the **Peripheral Blood Mononuclear Cell (PBMC) 3k dataset** from 10× Genomics.  The PBMC 3k data are commonly used in tutorials because they contain **2,700 single cells sequenced from a healthy donor** with **32 738 genes**【203656015162673†L205-L225】.  The raw sequencing data have been processed with the *cellranger* pipeline to produce three files: a sparse count matrix (`matrix.mtx`), gene annotations (`genes.tsv`) and cell barcodes (`barcodes.tsv`)【203656015162673†L205-L225】.  These files represent a sparse matrix of gene‑by‑cell counts and are the starting point for our analysis.

> **Why PBMCs?**  Peripheral blood mononuclear cells include T cells, B cells, natural killer cells and monocytes.  Understanding their transcriptional heterogeneity is important for immunology, vaccine development and disease research.  As highlighted in a 2024 National Academies report, advances in RNA‑sequencing technologies are strategically important and require coordinated investment because they impact health, agriculture, energy and national security【283141855268689†L61-L69】.  Demonstrating competence with a PBMC dataset thus aligns with broader U.S. national‑interest priorities.

## Repository contents

```
scrna_project/
├── analysis.py            # Main analysis script
├── README.md              # Documentation and usage instructions (this file)
├── pbmc3k_filtered/       # Decompressed original PBMC 3k data (large, not committed)
├── results/               # Output from the analysis script
│   ├── pbmc_sample_counts.csv
│   ├── cell_metadata.csv
│   ├── pca_components.csv
│   ├── tsne_plot.png
│   └── … (other intermediate files)
└── …
```

Only the sampled expression matrix and derived results are included in the repository.  The full PBMC 3k dataset is large (∼28 MB) and therefore not committed; however, you can download it from [Zenodo](https://zenodo.org/record/3581213) or the 10× Genomics website.

## Setup

This project uses only standard Python data‑science libraries (`numpy`, `pandas`, `scikit‑learn`, `scipy`, `matplotlib`).  These are already installed in most modern Python distributions.  No specialised single‑cell libraries (e.g. Scanpy, Seurat) are required.

Clone the repository and create a `virtualenv` if desired:

```bash
git clone <YOUR REPO URL>
cd scrna_project
python3 -m venv venv
source venv/bin/activate
pip install numpy pandas scikit‑learn scipy matplotlib
```

## Running the analysis

The main workflow is implemented in `analysis.py`.  By default the script expects the PBMC 3k files (`matrix.mtx`, `genes.tsv`, `barcodes.tsv`) to be located in `pbmc3k_filtered/filtered_gene_bc_matrices/hg19`.  Since these files are not committed, you should place them there after downloading and extracting `pbmc3k_filtered_gene_bc_matrices.tar.gz`.

To reproduce the results in this repository, run:

```bash
python scrna_project/analysis.py \
    --matrix_dir pbmc3k_filtered/filtered_gene_bc_matrices/hg19 \
    --n_cells_subsample 500 \
    --n_top_genes 1000 \
    --n_pcs 10 \
    --n_clusters 5 \
    --output_dir scrna_project/results
```

### Analysis steps

1. **Load the count matrix and annotations.**  The 10× Genomics PBMC 3k dataset consists of 32 738 genes and 2 700 cells【203656015162673†L205-L225】.  We load these into a sparse matrix along with gene symbols and cell barcodes.
2. **Subsample cells.**  To keep computations light, the pipeline randomly selects 500 cells.  Different seeds will result in different subsets.
3. **Select highly variable genes.**  Variance across cells is computed for each gene; the top 1 000 most variable genes are retained to capture biological signal.
4. **Log normalisation and scaling.**  Raw counts are transformed with `log1p` and standardised to zero mean and unit variance across cells.
5. **Dimensionality reduction.**  Principal component analysis (PCA) is used to reduce the data to 10 components.  These scores summarise major sources of variation.
6. **Clustering.**  KMeans clustering groups cells into five clusters based on PCA scores.  Clusters are arbitrary and do not correspond to known cell types; however, they illustrate how unsupervised methods can uncover structure in the data.
7. **Visualisation.**  A t‑SNE projection visualises cells in two dimensions, coloured by their cluster assignment.  The figure `tsne_plot.png` shows clear separation between clusters.

### Output files

After running the script, the `results/` directory will contain:

| File | Description |
| --- | --- |
| `pbmc_sample_counts.csv` | Scaled expression matrix (genes × cells) for the sampled cells and selected genes. |
| `cell_metadata.csv` | Metadata table with the barcode and cluster assignment for each sampled cell. |
| `pca_components.csv` | PCA scores (cells × principal components). |
| `tsne_plot.png` | t‑SNE scatter plot coloured by cluster. |

You can use these files for downstream analyses, such as exploring marker genes or integrating with additional datasets.

## Interpretation and next steps

This project provides a minimal working example of a scRNA‑seq pipeline.  To extend the analysis:

* **Assign cell types.**  Use known marker genes or reference atlases (e.g. the Tabula Muris or Human Cell Atlas) to map clusters to biological cell types.  Modern methods perform such *label transfer* to annotate new datasets based on reference datasets【389027015307756†L146-L165】.
* **Integrate multiple samples.**  The PBMC 3k dataset contains only one donor.  Integrating data from multiple donors or conditions requires batch‑correction methods and is an active area of research【35983544997238†L662-L667】.
* **Explore differential expression.**  Within each cluster, identify genes differentially expressed across conditions or timepoints.  Tools like Scanpy and Seurat provide convenient functions for this.
* **Scale up.**  This example processes 500 of the 2 700 cells.  You can increase `--n_cells_subsample` or remove subsampling entirely (though memory and CPU usage will increase).

### National interest context

The U.S. National Academies’ 2024 report on RNA science calls for coordinated federal investment in RNA‑sequencing technologies because of their broad impact on health, agriculture, energy and national security【283141855268689†L61-L69】.  Single‑cell transcriptomics, including studies of immune cell populations like PBMCs, supports these goals by revealing the cellular heterogeneity underlying immune responses and disease.  This small PBMC project therefore exemplifies how publicly available data can be re‑analysed and shared to advance scientific understanding within a nationally significant field.

## License

The code in this repository is released under the MIT License.  The PBMC 3k dataset is provided by 10× Genomics and is subject to their terms of use.