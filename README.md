# primer3-panel

A Python wrapper around Primer3 that returns candidate primer pairs for
Sanger genotyping. It takes a template and a target interval for each
amplicon. The calling workflow supplies those templates, evaluates genomic
specificity, and selects the final pairs.

## Install

Use Python 3.9 or later. From this directory, install the package and its
`primer3-py` dependency into the active Python environment.

```sh
python -m pip install .
```

For the manuscript's Conda setup, keep this directory beside `ms_final5`.
The manuscript environment installs it from `../primer3_panel`.

## Read and write TSV files

```sh
primer3-panel < amplicons.tsv > candidates.tsv
```

The input header must contain `amplicon_id`, `template`, `target_start`,
and `target_len`. Coordinates are relative to the supplied template.
`target_start` is zero-based and `target_len` is measured in bases.

The output has one row per candidate pair and reports primer sequences,
positions, product size, and Primer3 scores. If no pair passes the filters,
the amplicon still gets one row with `rank = 0` and Primer3's explanation
in the `*_explain` columns.

The same interface is available in Python. The returned rows follow the
column order in `COLS`.

```python
from primer3_panel import COLS, design

rows = design(amplicon_id, template, target_start, target_len)
```

## Defaults and manuscript use

The default settings request up to eight candidate pairs per amplicon,
a 400–500 bp product, and primer melting temperatures of 58–62 °C.
See [GLOBAL](primer3_panel/__init__.py) for the full settings. From Python,
pass `global_args` to replace the settings dictionary.

[The manuscript's primer design script](https://github.com/theboocock/base_editor_ms_final5/blob/master/analysis/11_validation_panel/02_primer_design.R)
looks for `primer3-panel` on `PATH`. Set `MS5_PRIMER3` to the executable's
full path if it is installed in another environment.
