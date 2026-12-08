#!/usr/bin/env python3
"""Explore cfRNA patient subtypes with PCA and unsupervised clustering."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.stats import kruskal
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.metrics import silhouette_score
from sklearn.preprocessing import StandardScaler


SCRIPT_DIR = Path(__file__).resolve().parent
NORMALIZED_MATRIX = (
    SCRIPT_DIR.parent
    / "2024_ngolab_cfRNA"
    / "Analysis_Scripts"
    / "normalized_pdac_genecount.csv.gz"
)
MISSING_LABELS = {"", "n/a", "na", "nan", "none reported"}


def load_data(input_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame, str]:
    metadata = pd.read_csv(input_dir / "pdac_meta.csv")
    metadata["SeqID"] = metadata["SeqID"].astype(str)
    metadata = metadata.drop_duplicates("SeqID").set_index("SeqID")
    metadata["Group"] = metadata["Group"].replace(
        {
            "Benign Pancreas": "Benign",
            "Cancer_other": "Other Cancer",
            "Islet Cell Tumor": "Other Cancer",
        }
    )

    if NORMALIZED_MATRIX.exists():
        matrix_path = NORMALIZED_MATRIX
        normalization = "provided cf-normalized + TMM counts"
    else:
        matrix_path = input_dir / "pdac_genecount.csv.gz"
        normalization = "CPM-normalized raw counts (fallback)"

    counts = pd.read_csv(matrix_path, index_col=0, compression="infer")
    counts.columns = counts.columns.astype(str)
    sample_ids = metadata.index[metadata.index.isin(counts.columns)]
    if len(sample_ids) != len(metadata) or len(sample_ids) != len(counts.columns):
        raise ValueError(
            "Count-matrix sample IDs do not exactly match metadata SeqIDs."
        )
    counts = counts.loc[:, sample_ids].apply(pd.to_numeric, errors="raise")
    if (counts.to_numpy() < 0).any():
        raise ValueError("Expression counts must be non-negative.")

    if normalization.startswith("CPM"):
        library_sizes = counts.sum(axis=0)
        if (library_sizes == 0).any():
            raise ValueError("At least one sample has zero total counts.")
        counts = counts.divide(library_sizes, axis="columns") * 1_000_000

    expression = np.log2(counts + 1)
    return expression, metadata.loc[sample_ids], normalization


def cramers_v(values: np.ndarray, clusters: np.ndarray) -> float:
    categories, category_codes = np.unique(values, return_inverse=True)
    cluster_codes, cluster_levels = pd.factorize(clusters, sort=True)
    table = np.zeros((len(categories), len(cluster_levels)), dtype=int)
    np.add.at(table, (category_codes, cluster_codes), 1)
    expected = np.outer(table.sum(axis=1), table.sum(axis=0)) / table.sum()
    chi_square = np.sum((table - expected) ** 2 / expected)
    denominator = table.sum() * min(table.shape[0] - 1, table.shape[1] - 1)
    return float(np.sqrt(chi_square / denominator)) if denominator > 0 else 0.0


def permutation_p_value(
    values: np.ndarray, clusters: np.ndarray, permutations: int, rng: np.random.Generator
) -> tuple[float, float]:
    observed = cramers_v(values, clusters)
    exceedances = 0
    shuffled = values.copy()
    for _ in range(permutations):
        rng.shuffle(shuffled)
        exceedances += cramers_v(shuffled, clusters) >= observed
    return observed, (exceedances + 1) / (permutations + 1)


def benjamini_hochberg(p_values: list[float]) -> np.ndarray:
    p = np.asarray(p_values, dtype=float)
    order = np.argsort(p)
    adjusted = np.empty_like(p)
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    adjusted[order] = np.minimum.accumulate(ranked[::-1])[::-1].clip(0, 1)
    return adjusted


def association_results(
    metadata: pd.DataFrame,
    clusters: pd.Series,
    permutations: int,
    seed: int,
) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    results: list[dict[str, object]] = []

    categorical_fields = [
        "Group",
        "Cohort",
        "Age.at.Collection",
        "Stage",
        "Grade",
        "Met_Site",
        "Outcome..NED..AWD..DOD",
    ]
    for field in categorical_fields:
        if field not in metadata:
            continue
        values = metadata[field].astype("string").str.strip()
        valid = values.notna() & ~values.str.lower().isin(MISSING_LABELS)
        values = values[valid]
        patient_clusters = clusters.loc[values.index]
        if len(values) < 20 or values.nunique() < 2:
            continue
        effect, p_value = permutation_p_value(
            values.to_numpy(dtype=str),
            patient_clusters.to_numpy(dtype=str),
            permutations,
            rng,
        )
        results.append(
            {
                "variable": field,
                "test": f"Cramer's V permutation ({permutations} shuffles)",
                "n": len(values),
                "effect_size": effect,
                "p_value": p_value,
            }
        )

    if "CA19_9" in metadata:
        values = pd.to_numeric(metadata["CA19_9"], errors="coerce")
        valid = values.notna() & np.isfinite(values)
        groups = [
            values[valid & (clusters == label)].to_numpy()
            for label in sorted(clusters.unique())
        ]
        groups = [group for group in groups if len(group) > 0]
        if valid.sum() >= 20 and len(groups) >= 2:
            statistic, p_value = kruskal(*groups)
            results.append(
                {
                    "variable": "CA19_9",
                    "test": "Kruskal-Wallis",
                    "n": int(valid.sum()),
                    "effect_size": np.nan,
                    "p_value": float(p_value),
                }
            )

    result_frame = pd.DataFrame(results)
    if not result_frame.empty:
        result_frame["q_value"] = benjamini_hochberg(
            result_frame["p_value"].tolist()
        )
    return result_frame


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input-dir",
        type=Path,
        default=SCRIPT_DIR,
        help="Folder containing pdac_genecount.csv.gz and pdac_meta.csv.",
    )
    parser.add_argument("--n-genes", type=int, default=1000)
    parser.add_argument("--permutations", type=int, default=999)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    if args.n_genes < 2 or args.permutations < 1:
        parser.error("--n-genes must be at least 2 and --permutations at least 1")

    output_dir = args.input_dir / "subtyping_results"
    output_dir.mkdir(parents=True, exist_ok=True)
    expression, metadata, normalization = load_data(args.input_dir)

    variances = expression.var(axis=1)
    selected_genes = variances.nlargest(min(args.n_genes, len(variances))).index
    selected = expression.loc[selected_genes].T
    if len(selected) < 4:
        raise ValueError("At least four matched samples are required.")

    n_components = min(20, len(selected) - 1, selected.shape[1])
    pca = PCA(n_components=n_components, random_state=args.seed)
    scores = pca.fit_transform(selected)
    clustering_scores = StandardScaler().fit_transform(scores[:, : min(10, n_components)])

    silhouette_by_k: list[tuple[int, float]] = []
    labels_by_k: dict[int, np.ndarray] = {}
    for k in range(2, min(6, len(selected) - 1) + 1):
        labels = KMeans(n_clusters=k, n_init=50, random_state=args.seed).fit_predict(
            clustering_scores
        )
        score = silhouette_score(clustering_scores, labels)
        silhouette_by_k.append((k, float(score)))
        labels_by_k[k] = labels
    best_k, best_silhouette = max(silhouette_by_k, key=lambda item: item[1])
    cluster_labels = pd.Series(
        [f"Cluster {label + 1}" for label in labels_by_k[best_k]],
        index=selected.index,
        name="Cluster",
    )

    coordinates = pd.DataFrame(
        {
            "SeqID": selected.index,
            "PC1": scores[:, 0],
            "PC2": scores[:, 1],
            "Cluster": cluster_labels.to_numpy(),
            "Silhouette_selected_k": best_k,
        }
    ).merge(metadata.reset_index(), on="SeqID", how="left")
    coordinates.to_csv(output_dir / "pca_coordinates_and_clusters.csv", index=False)
    pd.DataFrame(
        silhouette_by_k, columns=["k", "silhouette_score"]
    ).to_csv(output_dir / "silhouette_scores.csv", index=False)

    associations = association_results(
        metadata, cluster_labels, args.permutations, args.seed
    )
    associations.to_csv(output_dir / "cluster_metadata_associations.csv", index=False)

    sns.set_theme(style="whitegrid")
    figure, axes = plt.subplots(1, 3, figsize=(16, 5), constrained_layout=True)
    color_fields = [
        ("Cluster", "Cluster"),
        ("Group", "Clinical diagnosis"),
        ("Cohort", "Study cohort"),
    ]
    plot_data = coordinates.copy()
    for field, title in color_fields:
        sns.scatterplot(
            data=plot_data,
            x="PC1",
            y="PC2",
            hue=field,
            palette="tab10",
            s=55,
            alpha=0.85,
            edgecolor="white",
            linewidth=0.35,
            ax=axes[color_fields.index((field, title))],
        )
        axes[color_fields.index((field, title))].set_title(title)
        axes[color_fields.index((field, title))].set_xlabel(
            f"PC1 ({pca.explained_variance_ratio_[0] * 100:.1f}% variance)"
        )
        axes[color_fields.index((field, title))].set_ylabel(
            f"PC2 ({pca.explained_variance_ratio_[1] * 100:.1f}% variance)"
        )
        axes[color_fields.index((field, title))].legend(
            title=title, fontsize=8, title_fontsize=9, loc="best"
        )

    figure.suptitle(
        f"Unsupervised cfRNA patient subtyping: k={best_k}, "
        f"silhouette={best_silhouette:.3f}\n"
        f"Input: {normalization}; top {len(selected_genes)} variable genes",
        fontsize=13,
    )
    figure.savefig(output_dir / "patient_subtyping_pca.png", dpi=200)
    figure.savefig(output_dir / "patient_subtyping_pca.pdf")
    plt.close(figure)

    print(f"Samples: {len(selected)}; genes used: {len(selected_genes)}")
    print(f"Expression: {normalization}")
    print(f"Selected k={best_k} (silhouette={best_silhouette:.3f})")
    print(f"Results saved to: {output_dir}")
    if not associations.empty:
        print("\nCluster/metadata associations:")
        print(associations.to_string(index=False))


if __name__ == "__main__":
    main()
