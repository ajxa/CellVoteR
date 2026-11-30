# Resolve same-category ties left by the consensus vote

A secondary step applied after
[`resolve_consensus_labels()`](https://ajxa.github.io/CellVoteR/reference/resolve_consensus_labels.md).
Cells that the consensus left unassigned are re-examined: if every
method voted for a label from the *same* category (for example
`GPC, GPC, OPC, OPC`, all `"cancer"`), the cell is given a
category-level label such as `"cancer_unresolved"`. The category is
agreed on; only the fine label (state) is not, and the output keeps that
visible rather than guessing a state.

## Usage

``` r
resolve_category_ties(
  consensus,
  label_list,
  method_names,
  label_category,
  unassigned_label = "Unknown",
  suffix = "_unresolved"
)
```

## Arguments

- consensus:

  The list returned by
  [`resolve_consensus_labels()`](https://ajxa.github.io/CellVoteR/reference/resolve_consensus_labels.md)
  (elements `label` and `method`).

- label_list:

  Named list of per-method labels, as passed to
  [`resolve_consensus_labels()`](https://ajxa.github.io/CellVoteR/reference/resolve_consensus_labels.md)
  (e.g. `$labels` from
  [`run_cellvoter()`](https://ajxa.github.io/CellVoteR/reference/run_cellvoter.md)).

- method_names:

  Character vector. Names within `label_list` of the voting methods
  (e.g. `$method_names` from
  [`run_cellvoter()`](https://ajxa.github.io/CellVoteR/reference/run_cellvoter.md)).
  Tie-breakers are not used by this step.

- label_category:

  Named character vector mapping fine labels to their category, as
  returned in `$label_category` by
  [`load_markers()`](https://ajxa.github.io/CellVoteR/reference/load_markers.md).

- unassigned_label:

  Character scalar. The label used for unresolved cells in `consensus`.
  Defaults to `"Unknown"`, matching
  [`resolve_consensus_labels()`](https://ajxa.github.io/CellVoteR/reference/resolve_consensus_labels.md).

- suffix:

  Character scalar appended to the category name to form the output
  label. Defaults to `"_unresolved"`.

## Value

A named list of three equal-length factors:

- `label`:

  The label after this step.

- `method`:

  The decision rule, as in
  [`resolve_consensus_labels()`](https://ajxa.github.io/CellVoteR/reference/resolve_consensus_labels.md),
  with `"Same-category tie"` for cells changed by this step.

- `label_before_tie_step`:

  The consensus label before this step, so the step can be switched off
  downstream.

## Details

**Decision rule (per cell):**

1.  If the consensus label is not `unassigned_label`, it is kept.

2.  Otherwise the method votes are mapped to categories with
    `label_category`. If every vote is present, every vote maps to a
    known category, and all categories are identical, the cell is
    labelled `paste0(category, suffix)`.

3.  In all other cases (votes split across categories, a missing vote,
    or a label with no or an ambiguous category) the cell stays
    `unassigned_label`.

Cross-category ties (e.g. `Astrocyte, Astrocyte, GPC, GPC`, normal
versus cancer) are deliberately left unassigned: in such cells the
malignant/normal status itself is in doubt.

The step has no fitted parameters. The category for each label comes
from the `category` column of the marker table, via the `label_category`
element returned by
[`load_markers()`](https://ajxa.github.io/CellVoteR/reference/load_markers.md).

## See also

[`resolve_consensus_labels`](https://ajxa.github.io/CellVoteR/reference/resolve_consensus_labels.md),
[`load_markers`](https://ajxa.github.io/CellVoteR/reference/load_markers.md)

## Examples

``` r
if (FALSE) { # \dontrun{
markers <- load_markers(marker_panels$GBM$GBM_RNA_reference_panel_v1)
# ... prepare_sce(), run_cellvoter() ...
res <- run_cellvoter(sce)

consensus <- resolve_consensus_labels(
  label_list        = res$labels,
  method_names      = res$method_names,
  tie_breaker_names = res$tie_breaker_names
)

final <- resolve_category_ties(
  consensus      = consensus,
  label_list     = res$labels,
  method_names   = res$method_names,
  label_category = markers$label_category
)

table(final$method)
} # }
```
