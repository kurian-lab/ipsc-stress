"""Format timepoint labels and annotate the strongest hits in protein comparison plots."""


TIMEPOINT_LABELS = {"pulse_1": "pulse_1", "pulse_2": "pulse_2", "end_point": "end_point"}


def timepoint_label(timepoint):
    """Return the display label for a canonical timepoint identifier."""
    return TIMEPOINT_LABELS[timepoint]


def top_hit_indices(proteins, foldchange_column, fdr_column):
    hits = proteins.loc[proteins["FDR status"].eq("Significant")].copy()
    hits["abs_lfc"] = hits[foldchange_column].abs()
    ranked = hits.sort_values([fdr_column, "abs_lfc", "GENE"], ascending=[True, False, True])
    group_columns = ["Protein type", "Comparison"]
    unique = ranked.drop_duplicates([*group_columns, "HGNC_ID"])
    return unique.groupby(group_columns, sort=False).head(5).index


def draw_hit_labels(axis, anchors):
    lower, upper = axis.get_ylim()
    spacing = (upper - lower) * 0.035
    for category, points in anchors.items():
        points.sort(key=lambda point: point[1])
        positions = [lower + spacing]
        for _, y, _, _ in points:
            positions.append(max(y, positions[-1] + spacing))
        shift = max(0, positions[-1] - (upper - spacing))
        for (x, y, gene, color), position in zip(points, positions[1:]):
            axis.annotate(
                gene, xy=(x, y), xytext=(category + 0.46, position - shift),
                ha="right", va="center", fontsize=7, color=color, zorder=5,
                bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.85, "pad": 0.5},
                arrowprops={"arrowstyle": "-", "color": color, "lw": 0.65},
            )
