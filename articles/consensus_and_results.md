# Consensus and Results

After running the ensemble annotation methods, the next step is to
resolve the results into a final set of cell labels. This is done
through a configurable consensus resolution step. This step is
intentionally separate from the annotation methods, allowing you to
adjust voting parameters and run
[`resolve_consensus_labels()`](https://ajxa.github.io/CellVoteR/reference/resolve_consensus_labels.md)
without needing to re-running the entire annotation pipeline.

``` r

consensus <- resolve_consensus_labels(
  label_list        = results$labels,
  method_names      = results$method_names,
  tie_breaker_names = results$tie_breaker_names,
  unassigned_label  = "unknown",
  allow_even_split  = FALSE,
  ordered_tiebreak  = TRUE
)
```

## Decision hierarchy

The process of resolving a final label for each cell is based on a
simple voting scheme. Each of the four primary annotation workflows
casts a “vote” for a label, and the two global tie-breakers are then
used to resolve any ties.

For each cell, the following logic is applied in order:

1.  **Strong majority** — if one label receives strictly more than 50%
    of method votes (3 of 4 by default) it is assigned immediately.

2.  **Tie-breaker agreement** — if the two tie-breakers agree with each
    other *and* their shared label matches the leading candidate, that
    label is assigned.

3.  **Ordered tie-breaking** (`ordered_tiebreak = TRUE`, default) —
    tie-breaker 1 is tried first; if it matches the leading candidate
    the label is assigned. Otherwise tie-breaker 2 is tried.

4.  **Either tie-breaking** (`ordered_tiebreak = FALSE`) — either
    tie-breaker agreeing with the leading candidate is sufficient, with
    no priority between them.

5.  **Unresolved** — if every method disagrees (no leading candidate
    exists) or no tie-breaker resolves the split, `unassigned_label` is
    assigned.

## Voting parameters

| Parameter | Default | Effect |
|----|----|----|
| **allow_even_split** | **FALSE** | When **TRUE**, a 2-of-4 plurality is accepted as majority |
| **ordered_tiebreak** | **TRUE** | When **FALSE**, either tie-breaker can resolve a split |
| **unassigned_label** | **“Unknown”** | Label for unresolved cells |

## Same-category ties (optional second step)

Many unresolved cells are not cases of real doubt. If the four methods
vote `GPC, GPC, OPC, OPC`, every vote is a cancer label: the cell is
malignant and only its state is undecided. The consensus vote still
returns `unassigned_label` for it, because no single label wins.

[`resolve_category_ties()`](https://ajxa.github.io/CellVoteR/reference/resolve_category_ties.md)
is applied after
[`resolve_consensus_labels()`](https://ajxa.github.io/CellVoteR/reference/resolve_consensus_labels.md)
and handles these cells. When the consensus is unassigned and all method
votes belong to the same category of the marker table, the cell gets a
category-level label such as `cancer_unresolved` or `immune_unresolved`.
When the votes span categories (for example
`Astrocyte, Astrocyte, GPC, GPC`, normal against cancer) the cell stays
unassigned, because its malignant or normal status is itself in doubt.

The categories come from the `category` column of the marker table.
[`load_markers()`](https://ajxa.github.io/CellVoteR/reference/load_markers.md)
returns them as `$label_category`, recorded before `cancer` and `normal`
are merged into the `other` broad category.

``` r

final <- resolve_category_ties(
  consensus        = consensus,
  label_list       = results$labels,
  method_names     = results$method_names,
  label_category   = markers$label_category,
  unassigned_label = "unknown"   # must match the value used above
)

table(final$method)
```

The function returns `label`, `method` (cells it changed are marked
`"Same-category tie"`) and `label_before_tie_step`, the consensus label
before this step. Keeping both makes the step easy to switch off
downstream. Code that only needs malignant versus normal can read the
category from a `*_unresolved` label; code that needs states should
treat `*_unresolved` as missing.

The step has no parameters to fit.

## Saving labels back to the SCE

``` r

sce$cellVoteR_label  <- consensus$label
sce$cellVoteR_method <- consensus$method

# or, if the same-category tie step was applied
sce$cellVoteR_label  <- final$label
sce$cellVoteR_method <- final$method
sce$cellVoteR_label_before_tie_step <- final$label_before_tie_step
```

## Inspecting Results

### Summary tables

``` r

# Final label distribution
table(sce$cellVoteR_label)

# Decision method breakdown
table(sce$cellVoteR_method)

# Cross-tabulate label vs decision method
table(sce$cellVoteR_label, sce$cellVoteR_method)
```

### Per-method label distributions

Comparing individual method outputs before consensus is useful for
understanding where methods agree and disagree:

``` r

table(results$labels$method_1)   # cluster-based, full
table(results$labels$method_2)   # cluster-based, reduced
table(results$labels$method_3)   # enrichment-based, full
table(results$labels$method_4)   # enrichment-based, reduced
table(results$labels$global_1)   # tie-breaker 1
table(results$labels$global_2)   # tie-breaker 2
```

#### Method agreement

A useful diagnostic is to look at how often all four primary methods
agree:

``` r

label_df <- as.data.frame(results$labels[1:4])

# Proportion of cells where all four methods agree
mean(apply(label_df, 1, function(x) length(unique(x)) == 1L))

# Per-cell method agreement count
label_df$n_agree <- apply(label_df, 1, function(x) max(table(x)))
table(label_df$n_agree)
```

### Re-running consensus with different parameters

``` r

# allowing even splits
consensus_liberal <- resolve_consensus_labels(
  label_list        = results$labels,
  method_names      = results$method_names,
  tie_breaker_names = results$tie_breaker_names,
  unassigned_label  = "unknown",
  allow_even_split  = TRUE
)

table(consensus_liberal$label)

# Compare unresolved rate between settings
mean(consensus$label == "unknown")
mean(consensus_liberal$label == "unknown")
```
