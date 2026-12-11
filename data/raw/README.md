# Raw MOESM data

Place the supplementary tables in `MOESM13/` and `MOESM16/` below this
directory. CSV and XLSX tables are supported. Files named `MOESM13*.csv`,
`MOESM16*.csv`, `MOESM13*.xlsx`, or `MOESM16*.xlsx` may alternatively be
placed directly in this directory.

For the legacy table reader, declare the source energy unit as `J` or `pJ`.
A numeric column can use a first-row header such as `barrier (J)`,
`energy [pJ]`, or the unit symbol alone. A generic `value`, `barrier`, or
`energy` column can instead carry a unit in each cell (e.g. `2.24e-16 J`).
Keyword scans also accept headerless rows with inline units. Each worksheet
uses its own headers. If a cell and its column both declare a unit, they must
agree. For older bare-number tables, add the unit from the source documentation
before running extraction. A barrier of `2.24e-16 J` or `2.24e-4 pJ` gives
`0.000224 pJ` in the output.

The repository ZIP uploads at its root are snapshots of the repository, not
MOESM supplementary-data archives: neither contains MOESM13 or MOESM16. They
must not be treated as scientific sources or silently relabeled as raw data.

Until genuine raw tables are present and all three targets extract and validate,
the seeded barriers remain **raw MOESM verification pending**.
