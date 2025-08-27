"""
analysis.py
---------------

This script performs a simple single‑cell RNA‑sequencing (scRNA‑seq) analysis
on a small subset of the 10x Genomics PBMC 3k dataset.  It demonstrates
core steps of a typical scRNA‑seq workflow without relying on specialised
libraries such as Scanpy or Seurat.  The goal is to provide a clean and
reproducible pipeline that can be executed in constrained environments.

Key steps implemented in this script:

1. **Load the 10x Genomics count matrix.**  The PBMC 3k dataset is
   distributed as three files (`matrix.mtx`, `genes.tsv` and `barcodes.tsv`)
   containing counts for 32 738 genes across 2 700 peripheral blood
   mononuclear cells【203656015162673†L205-L225】.

2. **Randomly subsample cells.**  To keep the analysis lightweight, we
   randomly select a specified number of cells (`n_cells_subsample`),
   preserving the sparsity structure of the original matrix.

3. **Select highly variable genes.**  We compute the variance of each gene
   across the sampled cells and retain the top `n_top_genes` genes.  Highly
   variable genes capture most of the biological signal and reduce
   computational burden.

4. **Log normalisation and scaling.**  Raw UMI counts are log‑transformed
   using log1p and then standardised (zero mean and unit variance) across
   cells.  This roughly mimics the normalisation and scaling steps used in
   Seurat and Scanpy workflows.

5. **Dimensionality reduction.**  We perform principal component analysis
   (PCA) to reduce the data to a low‑dimensional representation.  PCA
   components capture major sources of variation in the data.

6. **Clustering.**  A simple KMeans algorithm is applied to the PCA scores to
   group cells into a predefined number of clusters.  Although this is not
   as sophisticated as graph‑based clustering used in modern pipelines, it
   serves as an illustrative example.

7. **Visualisation.**  The script generates a two‑dimensional t‑SNE
   projection of the cells coloured by their cluster assignments.  The
   resulting scatter plot is saved as a PNG file for inclusion in reports
   or a README.

The script produces several output files in the `results/` directory:

* `pbmc_sample_counts.csv`: log‑transformed, scaled expression matrix
  (genes × cells) for the subsampled cells and top variable genes.
* `cell_metadata.csv`: metadata for each sampled cell, including its
  barcode and assigned cluster.
* `pca_components.csv`: PCA scores for each cell (cell × principal
  components).
* `tsne_plot.png`: scatter plot of cells in t‑SNE space coloured by
  cluster.

Usage:

```bash
python analysis.py --matrix_dir /path/to/filtered_gene_bc_matrices/hg19 \
                   --n_cells_subsample 500 \
                   --n_top_genes 1000 \
                   --n_pcs 10 \
                   --n_clusters 5
```

If no arguments are provided, the script assumes the PBMC 3k files are
located in the directory `../pbmc3k_filtered/filtered_gene_bc_matrices/hg19`
relative to this script.

The pipeline is intentionally simple and is designed for educational
purposes.  It is not a replacement for specialised scRNA‑seq analysis tools.
"""

import argparse
import os
import numpy as np
import pandas as pd
import scipy.io as sio
from sklearn.decomposition import PCA
from sklearn.cluster import KMeans
from sklearn.manifold import TSNE
from sklearn.preprocessing import StandardScaler
import matplotlib.pyplot as plt


def load_10x_matrix(matrix_dir: str):
    """Load count matrix and annotations from a 10x Genomics directory.

    Parameters
    ----------
    matrix_dir : str
        Path to the directory containing `matrix.mtx`, `genes.tsv` and
        `barcodes.tsv` files.

    Returns
    -------
    mat : scipy.sparse.csr_matrix
        Sparse gene × cell count matrix.
    genes : pandas.DataFrame
        DataFrame with gene identifiers and symbols.
    barcodes : pandas.Series
        Series of cell barcodes.
    """
    matrix_path = os.path.join(matrix_dir, "matrix.mtx")
    genes_path = os.path.join(matrix_dir, "genes.tsv")
    barcodes_path = os.path.join(matrix_dir, "barcodes.tsv")

    # Read matrix in COO format then convert to CSR
    mat = sio.mmread(matrix_path).tocsr()
    # Read genes and barcodes
    genes = pd.read_csv(genes_path, sep="\t", header=None, names=["gene_id", "gene_symbol"])
    barcodes = pd.read_csv(barcodes_path, sep="\t", header=None, names=["barcode"])["barcode"]

    return mat, genes, barcodes


def select_variable_genes(mat: "np.ndarray", n_top_genes: int) -> np.ndarray:
    """Compute variance of each gene and return indices of top variable genes.

    Parameters
    ----------
    mat : scipy.sparse.csr_matrix
        Sparse gene × cell count matrix.
    n_top_genes : int
        Number of highly variable genes to select.

    Returns
    -------
    np.ndarray
        Array of indices corresponding to the top variable genes.
    """
    # Compute mean and mean of squares across cells for each gene
    n_cells = mat.shape[1]
    mean_counts = mat.mean(axis=1).A.flatten()
    mean_sq = mat.power(2).mean(axis=1).A.flatten()
    var = mean_sq - mean_counts ** 2
    # Sort in descending order and select top genes
    top_indices = np.argsort(-var)[:n_top_genes]
    return top_indices


def preprocess_and_reduce(mat: "np.ndarray", n_top_genes: int, n_cells_subsample: int,
                          n_pcs: int, n_clusters: int, random_state: int = 42):
    """Perform subsampling, variable gene selection, normalisation, PCA,
    clustering and t‑SNE visualisation.

    Returns
    -------
    Dict containing processed data and results.
    """
    # Subsample cells randomly
    np.random.seed(random_state)
    total_cells = mat.shape[1]
    if n_cells_subsample > total_cells:
        raise ValueError(f"Requested {n_cells_subsample} cells but dataset only has {total_cells} cells.")
    cell_indices = np.random.choice(total_cells, size=n_cells_subsample, replace=False)
    mat_sub = mat[:, cell_indices]

    # Select highly variable genes
    var_gene_idx = select_variable_genes(mat_sub, n_top_genes)
    mat_sub_var = mat_sub[var_gene_idx, :]

    # Convert to dense array for log1p transform and scaling
    mat_dense = mat_sub_var.toarray()
    # Log1p transformation
    mat_log = np.log1p(mat_dense)
    # Standardise features (genes) across cells
    scaler = StandardScaler(with_mean=True, with_std=True)
    mat_scaled = scaler.fit_transform(mat_log.T).T

    # PCA
    pca = PCA(n_components=n_pcs, random_state=random_state)
    pca_scores = pca.fit_transform(mat_scaled.T)  # shape: cells × pcs

    # KMeans clustering
    kmeans = KMeans(n_clusters=n_clusters, random_state=random_state)
    cluster_labels = kmeans.fit_predict(pca_scores)

    # t-SNE for 2D visualisation
    tsne = TSNE(n_components=2, random_state=random_state, perplexity=30)
    tsne_embedding = tsne.fit_transform(pca_scores)

    return {
        "subsample_indices": cell_indices,
        "var_gene_indices": var_gene_idx,
        "scaled_matrix": mat_scaled,
        "pca_scores": pca_scores,
        "cluster_labels": cluster_labels,
        "tsne_embedding": tsne_embedding,
    }


def save_results(results: dict, genes: pd.DataFrame, barcodes: pd.Series,
                 n_cells_subsample: int, n_top_genes: int, output_dir: str = "results"):
    """Save processed matrices, metadata and plots to disk.

    Parameters
    ----------
    results : dict
        Dictionary returned by ``preprocess_and_reduce``.
    genes : pandas.DataFrame
        Original gene annotations.
    barcodes : pandas.Series
        Original cell barcodes.
    n_cells_subsample : int
        Number of sampled cells.
    n_top_genes : int
        Number of top variable genes used.
    output_dir : str
        Directory where results will be saved.  Will be created if it does not exist.
    """
    os.makedirs(output_dir, exist_ok=True)
    # Extract variables
    subsample_idx = results["subsample_indices"]
    var_gene_idx = results["var_gene_indices"]
    mat_scaled = results["scaled_matrix"]
    pca_scores = results["pca_scores"]
    cluster_labels = results["cluster_labels"]
    tsne_embedding = results["tsne_embedding"]

    # Map gene and cell names
    selected_genes = genes.iloc[var_gene_idx]["gene_symbol"].reset_index(drop=True)
    sampled_barcodes = barcodes.iloc[subsample_idx].reset_index(drop=True)

    # Save scaled expression matrix (genes × cells)
    expr_df = pd.DataFrame(mat_scaled, index=selected_genes, columns=sampled_barcodes)
    expr_df.to_csv(os.path.join(output_dir, "pbmc_sample_counts.csv"))

    # Save cell metadata (barcode and cluster assignment)
    meta_df = pd.DataFrame({
        "barcode": sampled_barcodes,
        "cluster": cluster_labels
    })
    meta_df.to_csv(os.path.join(output_dir, "cell_metadata.csv"), index=False)

    # Save PCA scores
    pca_df = pd.DataFrame(pca_scores, index=sampled_barcodes,
                          columns=[f"PC{i+1}" for i in range(pca_scores.shape[1])])
    pca_df.to_csv(os.path.join(output_dir, "pca_components.csv"))

    # Plot and save t-SNE embedding coloured by cluster
    plt.figure(figsize=(6, 5))
    scatter = plt.scatter(tsne_embedding[:, 0], tsne_embedding[:, 1], c=cluster_labels,
                          cmap="tab10", s=12, alpha=0.8)
    plt.title("t-SNE of PBMC 3k sample (500 cells, top 1000 genes)")
    plt.xlabel("t-SNE 1")
    plt.ylabel("t-SNE 2")
    plt.tight_layout()
    # Add legend
    handles, labels = scatter.legend_elements()
    plt.legend(handles, [f"Cluster {lab}" for lab in range(len(handles))], title="Cluster")
    plt.savefig(os.path.join(output_dir, "tsne_plot.png"), dpi=300)
    plt.close()


def main():
    parser = argparse.ArgumentParser(description="Simple scRNA‑seq analysis pipeline")
    parser.add_argument("--matrix_dir", type=str,
                        default=os.path.join(os.path.dirname(__file__), "..", "pbmc3k_filtered",
                                            "filtered_gene_bc_matrices", "hg19"),
                        help="Directory containing matrix.mtx, genes.tsv and barcodes.tsv")
    parser.add_argument("--n_cells_subsample", type=int, default=500,
                        help="Number of cells to randomly sample")
    parser.add_argument("--n_top_genes", type=int, default=1000,
                        help="Number of highly variable genes to select")
    parser.add_argument("--n_pcs", type=int, default=10,
                        help="Number of principal components to compute")
    parser.add_argument("--n_clusters", type=int, default=5,
                        help="Number of clusters for KMeans")
    parser.add_argument("--output_dir", type=str, default="results",
                        help="Directory to save outputs")
    args = parser.parse_args()

    # Load data
    mat, genes, barcodes = load_10x_matrix(args.matrix_dir)

    # Run pipeline
    results = preprocess_and_reduce(mat, args.n_top_genes, args.n_cells_subsample,
                                    args.n_pcs, args.n_clusters)

    # Save outputs
    save_results(results, genes, barcodes, args.n_cells_subsample,
                 args.n_top_genes, args.output_dir)


if __name__ == "__main__":
    main()