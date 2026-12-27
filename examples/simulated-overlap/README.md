# Peak overlap

## Do equal peak counts mean equal agreement?

Two simulated pairs of reports contain six peak labels per replicate. Labels here are already matched across reports. The calculation only compares membership in sets.

![Do equal peak counts mean equal agreement?](results/figures/overlap.png)

**Read the figure.** Pair A shares five of seven distinct labels (71.4%). Pair B shares two of ten (20%). Identical list lengths can hide different membership. The comparison does not test differential binding or identify a cancer mechanism.

**Try it.** Remove a label found only in one replicate. The intersection stays fixed while the union shrinks. Why can the overlap score rise even though the shared evidence did not increase?

Run the example with base R 4.5 from the repository root. No network access is required.

```bash
cd examples/simulated-overlap
Rscript --vanilla example.R
Rscript --vanilla tests/example.R
```

[Example data](data/) · [Result table](results/tables/overlap.tsv) · [Code](example.R) · [Checks](tests/example.R)
