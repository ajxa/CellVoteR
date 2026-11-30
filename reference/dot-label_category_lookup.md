# Map fine labels to their original category

Map fine labels to their original category

## Usage

``` r
.label_category_lookup(labels, categories)
```

## Arguments

- labels, categories:

  Character vectors of equal length (one entry per fine marker row).

## Value

Named character vector, one entry per unique label. Labels found under
more than one category are set to `NA` with a warning.
