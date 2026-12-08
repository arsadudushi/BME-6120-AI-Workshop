#!/usr/bin/env python3
"""Map Moore et al. PDAC cfRNA markers to annotated GSE111672 tumor cells."""

from __future__ import annotations

import argparse
import tempfile
import urllib.request
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu


SCRIPT_DIR = Path(__file__).resolve().parent
ANALYSIS_DIR = SCRIPT_DIR.parent / "2024_ngolab_cfRNA" / "Analysis_Scripts"
METADATA_PATH = SCRIPT_DIR / "pdac_meta.csv"
RAW_COUNTS_PATH = SCRIPT_DIR / "pdac_genecount.csv.gz"
NORMALIZED_COUNTS_PATH = ANALYSIS_DIR / "normalized_pdac_genecount.csv.gz"
GEO_BASE_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/"
    "GSE111nnn/GSE111672/suppl/"
)
GEO_FILES = {
    "PDAC-A": "GSE111672_PDAC-A-indrop-filtered-expMat.txt.gz",
    "PDAC-B": "GSE111672_PDAC-B-indrop-filtered-expMat.txt.gz",
}
SPATIAL_SAMPLES = [
    ("PDAC-A-ST1", "GSM3036911", "GSM3036911.tsv.gz"),
    ("PDAC-B-ST1", "GSM3405534", "GSM3405534_PDAC-B-ST1.tsv.gz"),
    ("PDAC-A-ST2", "GSM4100721", "GSM4100721_PDAC-A-st2.tsv.gz"),
    ("PDAC-A-ST3", "GSM4100722", "GSM4100722_PDAC-A-st3.tsv.gz"),
    ("PDAC-B-ST2", "GSM4100723", "GSM4100723_PDAC-B-st2.tsv.gz"),
    ("PDAC-B-ST3", "GSM4100724", "GSM4100724_PDAC-B-st3.tsv.gz"),
]


def benjamini_hochberg(p_values: np.ndarray) -> np.ndarray:
    order = np.argsort(p_values)
    ranked = p_values[order] * len(p_values) / np.arange(1, len(p_values) + 1)
    adjusted = np.minimum.accumulate(ranked[::-1])[::-1].clip(0, 1)
    result = np.empty_like(adjusted)
    result[order] = adjusted
    return result


def find_moore_markers() -> tuple[pd.DataFrame, str]:
    metadata = pd.read_csv(METADATA_PATH)
    metadata["SeqID"] = metadata["SeqID"].astype(str)
    metadata = metadata.set_index("SeqID")
    metadata["Group"] = metadata["Group"].replace(
        {
            "Benign Pancreas": "Benign",
            "Cancer_other": "Other Cancer",
            "Islet Cell Tumor": "Other Cancer",
        }
    )
    if NORMALIZED_COUNTS_PATH.exists():
        counts_path = NORMALIZED_COUNTS_PATH
        data_source = "Moore-provided normalized counts"
    else:
        counts_path = RAW_COUNTS_PATH
        data_source = "raw counts with CPM fallback normalization"

    counts = pd.read_csv(counts_path, index_col=0, compression="infer")
    counts.columns = counts.columns.astype(str)
    training_ids = metadata.index[
        (metadata["Cohort"] == "CEDAR") & metadata.index.isin(counts.columns)
    ]
    if len(training_ids) == 0:
        raise ValueError("No CEDAR training samples matched the count matrix.")
    counts = counts.loc[:, training_ids].apply(pd.to_numeric, errors="raise")
    if (counts.to_numpy() < 0).any():
        raise ValueError("Expression counts must be non-negative.")
    if counts_path == RAW_COUNTS_PATH:
        library_sizes = counts.sum(axis=0)
        if (library_sizes == 0).any():
            raise ValueError("At least one training sample has zero total counts.")
        counts = counts.divide(library_sizes, axis="columns") * 1_000_000

    labels = metadata.loc[training_ids, "Group"].eq("PDAC").to_numpy()
    if labels.sum() < 2 or (~labels).sum() < 2:
        raise ValueError("The CEDAR cohort needs PDAC and non-PDAC samples.")

    values = counts.to_numpy(dtype=float)
    variable = values.var(axis=1, ddof=1) > 1
    values = values[variable]
    genes = counts.index.to_numpy()[variable].astype(str)

    case = labels
    control = ~labels
    test = mannwhitneyu(
        values[:, case],
        values[:, control],
        axis=1,
        alternative="two-sided",
        method="asymptotic",
        use_continuity=True,
    )
    p_values = np.nan_to_num(test.pvalue, nan=1.0)
    q_values = benjamini_hochberg(p_values)
    log_fc = np.log2(values[:, case].mean(axis=1) + 1) - np.log2(
        values[:, control].mean(axis=1) + 1
    )
    marker_table = pd.DataFrame(
        {"Gene": genes, "Log2FC": log_fc, "PValue": p_values, "FDR": q_values}
    )
    marker_table = marker_table.loc[marker_table["FDR"] < 0.05].sort_values(
        "FDR", kind="stable"
    )
    if marker_table.empty:
        raise ValueError(
            "No Moore-style DE genes passed FDR < 0.05 in CEDAR. "
            "Check that the provided normalized matrix is available."
        )
    return marker_table.reset_index(drop=True), data_source


def read_annotated_cells(
    path: Path, marker_genes: list[str], min_cells: int
) -> tuple[pd.DataFrame, pd.DataFrame]:
    annotation_row = pd.read_csv(
        path, sep="\t", header=None, nrows=1, compression="gzip"
    ).iloc[0]
    cell_types = annotation_row.iloc[1:].astype(str).str.strip().to_numpy()
    if len(cell_types) == 0 or pd.isna(cell_types).any():
        raise ValueError(f"No valid cell annotations found in {path.name}.")

    marker_positions = {gene: idx for idx, gene in enumerate(marker_genes)}
    marker_counts = np.zeros((len(marker_genes), len(cell_types)), dtype=float)
    library_sizes = np.zeros(len(cell_types), dtype=float)
    found: set[str] = set()
    row_count = 0

    for chunk in pd.read_csv(
        path,
        sep="\t",
        header=None,
        skiprows=1,
        chunksize=500,
        compression="gzip",
    ):
        genes = chunk.iloc[:, 0].astype(str)
        values = chunk.iloc[:, 1:].to_numpy(dtype=float)
        if values.shape[1] != len(cell_types):
            raise ValueError(f"Cell labels do not match matrix width in {path.name}.")
        library_sizes += values.sum(axis=0)
        row_count += len(chunk)
        selected = np.flatnonzero(genes.isin(marker_positions).to_numpy())
        for row_idx in selected:
            gene = genes.iloc[row_idx]
            marker_counts[marker_positions[gene]] = values[row_idx]
            found.add(gene)

    if row_count == 0 or (library_sizes <= 0).any():
        raise ValueError(f"Empty matrix or zero-count cells in {path.name}.")
    if not found:
        raise ValueError(
            f"No Moore marker genes overlap the gene symbols in {path.name}."
        )

    expression = np.log1p(marker_counts / library_sizes * 10_000)
    present = np.array([gene in found for gene in marker_genes])
    expression = expression[present]
    raw_counts = marker_counts[present]
    genes_present = np.asarray(marker_genes)[present]

    records: list[dict[str, object]] = []
    for cell_type in pd.unique(cell_types):
        cells = cell_types == cell_type
        n_cells = int(cells.sum())
        if n_cells < min_cells:
            continue
        means = expression[:, cells].mean(axis=1)
        detected = (raw_counts[:, cells] > 0).mean(axis=1) * 100
        records.extend(
            {
                "Cell_Type": cell_type,
                "Gene": gene,
                "Mean_Log1p_CPM10k": mean,
                "Pct_Cells_Expressing": pct,
                "N_Cells": n_cells,
            }
            for gene, mean, pct in zip(genes_present, means, detected)
        )

    summary = pd.DataFrame.from_records(records)
    if summary.empty:
        raise ValueError(
            f"No cell types have at least {min_cells} cells in {path.name}."
        )
    return summary, pd.DataFrame(
        {
            "Cell_Type": pd.Series(cell_types).value_counts().index,
            "N_Cells": pd.Series(cell_types).value_counts().values,
        }
    )


def read_spatial_sample(path: Path, sample: str, genes_to_plot: list[str]) -> pd.DataFrame:
    columns = pd.read_csv(
        path, sep="\t", header=0, nrows=0, compression="gzip"
    ).columns
    genes_by_row = str(columns[0]).strip() == "Genes"
    values_by_gene: dict[str, np.ndarray] = {}

    if genes_by_row:
        spot_ids = np.asarray(columns[1:], dtype=str)
        library_sizes = np.zeros(len(spot_ids), dtype=float)
        for chunk in pd.read_csv(
            path, sep="\t", header=0, chunksize=500, compression="gzip"
        ):
            gene_names = chunk.iloc[:, 0].astype(str)
            values = chunk.iloc[:, 1:].to_numpy(dtype=float)
            library_sizes += values.sum(axis=0)
            selected = np.flatnonzero(gene_names.isin(genes_to_plot).to_numpy())
            for row_idx in selected:
                values_by_gene[gene_names.iloc[row_idx]] = values[row_idx]
    else:
        gene_names = [str(column) for column in columns[1:]]
        spot_ids_list: list[str] = []
        library_chunks: list[np.ndarray] = []
        expression_chunks: dict[str, list[np.ndarray]] = {
            gene: [] for gene in genes_to_plot if gene in gene_names
        }
        selected_genes = list(expression_chunks)
        for chunk in pd.read_csv(
            path,
            sep="\t",
            header=0,
            index_col=0,
            chunksize=100,
            compression="gzip",
        ):
            spot_ids_list.extend(chunk.index.astype(str))
            library_chunks.append(chunk.sum(axis=1).to_numpy(dtype=float))
            for gene in selected_genes:
                expression_chunks[gene].append(
                    chunk[gene].to_numpy(dtype=float)
                )
        spot_ids = np.asarray(spot_ids_list, dtype=str)
        library_sizes = np.concatenate(library_chunks)
        values_by_gene = {
            gene: np.concatenate(chunks)
            for gene, chunks in expression_chunks.items()
        }

    if len(spot_ids) == 0 or (library_sizes <= 0).any():
        raise ValueError(f"Empty spatial matrix or zero-count spots in {path.name}.")
    coordinates = pd.Series(spot_ids).str.extract(r"^\s*(\d+)[xX](\d+)\s*$")
    if coordinates.isna().any().any():
        bad_spots = pd.Series(spot_ids)[coordinates.isna().any(axis=1)].head(3).tolist()
        raise ValueError(f"Could not parse spatial spot coordinates: {bad_spots}")

    records: list[dict[str, object]] = []
    for gene in genes_to_plot:
        if gene not in values_by_gene:
            continue
        normalized = np.log1p(values_by_gene[gene] / library_sizes * 10_000)
        records.extend(
            {
                "Sample": sample,
                "Gene": gene,
                "Spot": spot,
                "Row": int(row),
                "Column": int(column),
                "Mean_Log1p_CPM10k": value,
            }
            for spot, row, column, value in zip(
                spot_ids, coordinates[0], coordinates[1], normalized
            )
        )
    result = pd.DataFrame.from_records(records)
    if result.empty:
        raise ValueError(f"None of the selected markers were found in {path.name}.")
    return result


def make_spatial_plot(data: pd.DataFrame, output_path: Path) -> None:
    samples = data["Sample"].drop_duplicates().tolist()
    genes = data["Gene"].drop_duplicates().tolist()
    figure, axes = plt.subplots(
        len(samples),
        len(genes),
        figsize=(4.2 * len(genes), 2.65 * len(samples)),
        squeeze=False,
    )
    figure.subplots_adjust(left=0.11, right=0.92, top=0.93, bottom=0.06, hspace=0.3)

    for col_idx, gene in enumerate(genes):
        gene_data = data[data["Gene"] == gene]
        vmax = max(float(gene_data["Mean_Log1p_CPM10k"].quantile(0.99)), 0.1)
        mappable = None
        for row_idx, sample in enumerate(samples):
            axis = axes[row_idx, col_idx]
            subset = gene_data[gene_data["Sample"] == sample]
            mappable = axis.scatter(
                subset["Column"],
                subset["Row"],
                c=subset["Mean_Log1p_CPM10k"],
                cmap="viridis",
                vmin=0,
                vmax=vmax,
                s=17,
                marker="s",
                linewidths=0,
            )
            axis.invert_yaxis()
            axis.set_aspect("equal", adjustable="datalim")
            if row_idx == 0:
                axis.set_title(gene, fontsize=12)
            if col_idx == 0:
                axis.set_ylabel(sample)
            if row_idx == len(samples) - 1:
                axis.set_xlabel("Spot column")
            else:
                axis.set_xticklabels([])
            if col_idx != 0:
                axis.set_yticklabels([])
        figure.colorbar(
            mappable,
            ax=axes[:, col_idx].tolist(),
            shrink=0.8,
            pad=0.02,
            label="log1p(CPM × 10,000)",
        )

    figure.suptitle(
        "Spatial expression of selected Moore cfRNA markers in GSE111672",
        y=0.995,
        fontsize=14,
    )
    figure.savefig(output_path, dpi=220, bbox_inches="tight")
    plt.close(figure)


def make_dotplot(
    summaries: dict[str, pd.DataFrame],
    marker_table: pd.DataFrame,
    output_path: Path,
    min_cells: int,
) -> None:
    genes = marker_table["Gene"].tolist()
    max_expression = max(
        float(summary["Mean_Log1p_CPM10k"].max()) for summary in summaries.values()
    )
    max_expression = max(max_expression, 1.0)
    width_ratios = [
        max(1, summary["Cell_Type"].nunique()) for summary in summaries.values()
    ]
    figure_height = max(8.5, 0.32 * len(genes))
    figure, axes = plt.subplots(
        1,
        len(summaries),
        figsize=(17, figure_height),
        sharey=True,
        gridspec_kw={"width_ratios": width_ratios},
    )
    figure.subplots_adjust(left=0.08, right=0.94, top=0.82, bottom=0.31, wspace=0.04)
    axes = np.atleast_1d(axes)
    y_positions = {gene: idx for idx, gene in enumerate(genes)}
    color_mappable = None

    for axis, (tumor, summary) in zip(axes, summaries.items()):
        cell_types = summary["Cell_Type"].drop_duplicates().tolist()
        x_positions = {cell_type: idx for idx, cell_type in enumerate(cell_types)}
        xs = summary["Cell_Type"].map(x_positions).to_numpy()
        ys = summary["Gene"].map(y_positions).to_numpy()
        sizes = 12 + summary["Pct_Cells_Expressing"].to_numpy() * 1.4
        color_mappable = axis.scatter(
            xs,
            ys,
            c=summary["Mean_Log1p_CPM10k"],
            s=sizes,
            cmap="viridis",
            vmin=0,
            vmax=max_expression,
            alpha=0.9,
            edgecolors="none",
        )
        axis.set_xticks(range(len(cell_types)), cell_types, rotation=75, ha="right")
        axis.set_yticks(range(len(genes)), genes)
        axis.invert_yaxis()
        n_cells_shown = summary.groupby("Cell_Type")["N_Cells"].first().sum()
        axis.set_title(f"{tumor} ({n_cells_shown} cells shown)")
        axis.set_xlabel(f"Author-annotated cell type (n ≥ {min_cells})")
        axis.grid(axis="y", alpha=0.2)
        axis.set_axisbelow(True)

    axes[0].set_ylabel("Moore CEDAR PDAC-vs-control DE genes")
    colorbar = figure.colorbar(
        color_mappable, ax=axes.tolist(), shrink=0.78, pad=0.025
    )
    colorbar.set_label("Mean log1p(CPM × 10,000)")
    size_legend = [
        Line2D(
            [],
            [],
            marker="o",
            linestyle="",
            color="gray",
            markersize=np.sqrt(12 + pct * 1.4),
            label=f"{pct}% cells",
        )
        for pct in (10, 50, 90)
    ]
    figure.legend(
        handles=size_legend,
        title="% cells with detected gene",
        loc="upper center",
        ncol=3,
        bbox_to_anchor=(0.52, 0.915),
        frameon=False,
    )
    figure.suptitle(
        "Moore et al. cfRNA markers across GSE111672 PDAC single cells\n"
        "Tumor-cell expression suggests a possible source, not proof of cfRNA origin",
        y=0.98,
        fontsize=13,
    )
    figure.savefig(output_path, dpi=220, bbox_inches="tight")
    plt.close(figure)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=SCRIPT_DIR / "cell_source_results",
        help="Directory for marker tables and PNG figure.",
    )
    parser.add_argument(
        "--min-cells",
        type=int,
        default=10,
        help="Minimum cells required to display an annotated cell type per tumor.",
    )
    args = parser.parse_args()
    if args.min_cells < 1:
        parser.error("--min-cells must be positive")

    args.output_dir.mkdir(parents=True, exist_ok=True)
    marker_table, count_source = find_moore_markers()
    marker_table.to_csv(args.output_dir / "moore_training_markers.csv", index=False)
    print(
        f"Found {len(marker_table)} CEDAR training-set DE markers "
        f"using {count_source}."
    )

    summaries: dict[str, pd.DataFrame] = {}
    spatial_tables: list[pd.DataFrame] = []
    with tempfile.TemporaryDirectory(prefix="gse111672_") as temp_dir:
        for tumor, filename in GEO_FILES.items():
            local_path = Path(temp_dir) / filename
            print(f"Downloading {tumor} annotated expression matrix...")
            urllib.request.urlretrieve(GEO_BASE_URL + filename, local_path)
            summary, _ = read_annotated_cells(
                local_path,
                marker_table["Gene"].tolist(),
                args.min_cells,
            )
            summary.insert(0, "Tumor", tumor)
            summaries[tumor] = summary
            n_cells_shown = summary.groupby("Cell_Type")["N_Cells"].first().sum()
            print(
                f"{tumor}: {n_cells_shown} cells across "
                f"{summary['Cell_Type'].nunique()} displayed cell types; "
                f"{summary['Gene'].nunique()} markers overlap."
            )

        shared_genes = set.intersection(
            *(set(summary["Gene"]) for summary in summaries.values())
        )
        plot_markers = marker_table.loc[
            marker_table["Gene"].isin(shared_genes)
        ].copy()
        if plot_markers.empty:
            raise ValueError("No Moore markers overlap both GSE111672 tumor matrices.")
        print(
            f"Displaying {len(plot_markers)} markers shared by PDAC-A and PDAC-B "
            f"out of {len(marker_table)} significant Moore markers."
        )

        spatial_genes = [
            gene
            for gene in ("SERPINA1", "CRP", "CD37")
            if gene in set(plot_markers["Gene"])
        ]
        if not spatial_genes:
            spatial_genes = plot_markers["Gene"].head(3).tolist()
        for sample, accession, filename in SPATIAL_SAMPLES:
            local_path = Path(temp_dir) / filename
            sample_prefix = accession[:7]
            spatial_url = (
                f"https://ftp.ncbi.nlm.nih.gov/geo/samples/"
                f"{sample_prefix}nnn/{accession}/suppl/{filename}"
            )
            print(f"Downloading {sample} spatial expression matrix...")
            urllib.request.urlretrieve(spatial_url, local_path)
            spatial_tables.append(
                read_spatial_sample(local_path, sample, spatial_genes)
            )

    combined = pd.concat(summaries.values(), ignore_index=True)
    combined = combined.merge(
        marker_table[["Gene", "Log2FC", "FDR"]],
        on="Gene",
        how="left",
        validate="many_to_one",
    )
    combined.to_csv(
        args.output_dir / "marker_expression_by_cell_type.csv", index=False
    )
    figure_path = args.output_dir / "moore_markers_by_cell_type.png"
    make_dotplot(summaries, plot_markers, figure_path, args.min_cells)
    print(f"Saved figure: {figure_path}")
    print(f"Saved expression summary: {args.output_dir / 'marker_expression_by_cell_type.csv'}")

    spatial_data = pd.concat(spatial_tables, ignore_index=True)
    spatial_data.to_csv(
        args.output_dir / "spatial_marker_expression.csv", index=False
    )
    spatial_figure_path = args.output_dir / "moore_markers_spatial_maps.png"
    make_spatial_plot(spatial_data, spatial_figure_path)
    print(f"Saved spatial figure: {spatial_figure_path}")


if __name__ == "__main__":
    main()
