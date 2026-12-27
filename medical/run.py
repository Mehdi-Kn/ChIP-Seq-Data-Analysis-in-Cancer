"""Compare within-tissue and between-tissue agreement using precomputed overlaps."""

from charts import (
    DATA,
    figure,
    finish,
    read,
    save,
    verify,
    INK,
    TEAL,
    RUST,
    BLUE,
    GRAY,
    np,
    pd,
)
from itertools import combinations

verify()
meta = read(DATA / "profiles.tsv").sort_values(["tissue", "replicate"])
over = read(DATA / "overlaps.tsv")
assert len(meta) == 18 and meta.accession.is_unique and meta.tissue.nunique() == 15
ids = meta.accession.tolist()
tissue = meta.set_index("accession").tissue
assert (over.shared <= over[["n_first", "n_second"]].min(axis=1)).all()
over["jaccard"] = over.shared / (over.n_first + over.n_second - over.shared)
over["same_tissue"] = over["first"].map(tissue) == over.second.map(tissue)
for width, sub in over.groupby("width"):
    assert len(sub) == 153 and sub.same_tissue.sum() == 3
    assert set(zip(sub["first"], sub.second)) == set(combinations(sorted(ids), 2))
save(over, "jaccard")
summary = (
    over.groupby(["width", "same_tissue"])
    .jaccard.agg(["size", "median", "min", "max"])
    .reset_index()
)
save(summary, "sensitivity")
one = over[over.width == 1000]
matrix = np.ones((18, 18))
for r in one.itertuples():
    i, j = ids.index(r.first), ids.index(r.second)
    matrix[i, j] = matrix[j, i] = r.jaccard
labels = [f"{r.tissue}.{r.replicate}" for r in meta.itertuples()]
save(
    pd.DataFrame(matrix, columns=labels, index=labels)
    .rename_axis("profile")
    .reset_index(),
    "matrix",
)
source = "GSE32222   /   ER ChIP-seq in primary breast tumors   •   hg18 MACS summaries, Ross-Innes et al."
fig = figure(
    "Do repeat assays agree more than different tumors?",
    "Peak midpoints in 1 kb bins. Outlined cells compare profiles from the same tumor. Diagonal hidden.",
    10,
    8,
)
ax = fig.add_axes([0.12, 0.16, 0.7, 0.68])
np.fill_diagonal(matrix, np.nan)
im = ax.imshow(matrix, cmap="viridis", vmin=0, vmax=np.nanmax(matrix))
ax.set_xticks(range(18), labels, rotation=65, ha="right", fontsize=8)
ax.set_yticks(range(18), labels, fontsize=8)
for r in one[one.same_tissue].itertuples():
    i, j = ids.index(r.first), ids.index(r.second)
    ax.scatter(
        [i, j],
        [j, i],
        marker="s",
        s=210,
        facecolors="none",
        edgecolors="white",
        linewidths=1.6,
    )
fig.colorbar(
    im, cax=fig.add_axes([0.85, 0.28, 0.026, 0.45]), label="Jaccard similarity"
)
finish(fig, "overlap", source)
fig = figure(
    "Agreement changes with the size of the genomic bin",
    "Each dot represents an assay pair. Vertical jitter is for visibility only. Pairs share assays.",
    10,
    5.8,
)
ax = fig.add_axes([0.17, 0.19, 0.76, 0.60])
rng = np.random.default_rng(42)
for i, (width, sub) in enumerate(over.groupby("width")):
    for same, c, label in [
        (False, BLUE, "Different tumors"),
        (True, RUST, "Same tumor"),
    ]:
        x = sub.loc[sub.same_tissue == same, "jaccard"]
        y = i + (0.13 if same else -0.13)
        ax.scatter(
            x,
            y + rng.uniform(-0.09, 0.09, len(x)),
            s=36 if same else 10,
            c=c,
            alpha=1 if same else 0.4,
            label=label if i == 0 else None,
        )
        ax.plot(
            x.median(),
            y,
            marker="|",
            color=INK,
            mew=2,
            ms=20,
            label="Median" if not same and i == 0 else None,
        )
ax.set_yticks([0, 1, 2], ["500 bp", "1 kb", "2 kb"])
ax.set(xlabel="Intersection / union of occupied bins", ylim=(-0.45, 2.5))
ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1), ncol=3, frameon=False)
finish(fig, "bin_width", source)
print(summary.to_string(index=False))
