"""Calculate the UMAP label positions and marker-expression summaries used in Figure 1."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter
from fig12 import CELL, NAMES, GENES


LABEL_GENES = ["TNNT1", "MYH2", "MYH1", None, "PDGFRA", "PECAM1", "RGS5", "MYH11",
               "PAX7", "PTPRC", "ADIPOQ", None]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True, help="Plot input root containing atlas/.")
    args = parser.parse_args()
    atlas = args.inputs / "atlas"
    dest = args.inputs / "source_data/fig12"
    dest.mkdir(exist_ok=True, parents=True)
    nuclei = pd.read_csv(atlas / "all_retained_nuclei_umap.tsv.gz", sep="\t")
    nuclei = nuclei.iloc[np.random.default_rng(20261101).permutation(len(nuclei))]
    markers = pd.read_csv(atlas / "marker_dotplot_data.tsv", sep="\t")
    anchors = []
    for cell, label, gene in zip(CELL, NAMES, LABEL_GENES):
        coords = nuclei.loc[nuclei.cell_type.eq(cell), ["UMAP1","UMAP2"]]
        density, xs, ys = np.histogram2d(coords.UMAP1, coords.UMAP2, bins=64)
        i, j = np.unravel_index(np.argmax(gaussian_filter(density,1.5)), density.shape)
        center = np.array([(xs[i] + xs[i+1]) / 2, (ys[j] + ys[j+1]) / 2])
        nearest = coords.loc[((coords - center)**2).sum(axis=1).idxmin()]
        frac = np.nan
        if gene:
            marker = markers[markers.gene_symbol.eq(gene)]
            row = marker.loc[marker.cell_type.eq(cell)].iloc[0]
            if row.mean_log1p_normalized != marker.mean_log1p_normalized.max():
                raise ValueError(f"Unexpected marker distribution for {gene}, {cell}")
            frac = row.fraction_detected
        anchors.append(dict(cell_type=cell, label=label, marker=gene or "", n=len(coords),
                            UMAP1=nearest.UMAP1, UMAP2=nearest.UMAP2, fraction_detected=frac))
    pd.DataFrame(anchors).sort_values("UMAP1").to_csv(dest / "Fig1_label_anchors.tsv", sep="\t", index=False)
    plotted = markers[markers.gene_symbol.isin(GENES)].copy()
    if len(plotted) != len(GENES) * len(CELL):
        raise ValueError("Expected complete cell-class by marker table")
    plotted["relative_mean"] = plotted.groupby("gene_symbol").mean_log1p_normalized.transform(
        lambda group: (group-group.min()) / (group.max()-group.min()))
    plotted.to_csv(dest / "Fig1_marker_summary.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
