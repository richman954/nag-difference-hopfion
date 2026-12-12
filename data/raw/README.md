# Raw barrier data

The original Figure 5 and Extended Data Figure 9 XLSX attachments from Chen et al. are in [nature_source_data](nature_source_data/). The [receipt](nature_source_data/source_receipt.json) records the publisher labels, URLs, original filenames, retrieval times, lengths and SHA-256 digests. Each link returned the same workbook bytes.

From the repository root, `python -m nagdiff.extraction` audits both attachments. An explicit `--raw` accepts the parent directory or the directory containing the pair. Competing or split layouts trigger fallback. Repository snapshot ZIPs and filename-matched CSVs cannot supply publisher provenance. [Protocol](../../docs/raw_extraction_protocol.md)

## Inspect a legacy table

For older MOESM tables, run the following command with the directory containing your files.

```sh
python -m nagdiff.extraction --legacy-candidates --raw path/to/tables --out legacy_candidates.json
```

Use `MOESM13.csv` for merger and collapse (cells B2 and B3) and `MOESM16.csv` for escape (B2). This is the `--mode strict` layout. Strict mode skips positions that contradict an explicit transition label. For `--mode heuristic`, provide labeled rows in CSV or XLSX files named `MOESM13*` or `MOESM16*`, or in matching subdirectories. The default `auto` mode uses the fixed layout if all three candidates are present, then falls back to the keyword scan for incomplete layouts.

Declare the energy unit in the column header (e.g. `barrier (J)` or `energy [pJ]`) or in the cell (e.g. `2.24e-16 J`). Headerless keyword rows require inline units. A cell and its header must agree. Each worksheet has its own headers. The reader uses the same conversion as the workbook audit, so `2.24e-16 J`, `2.24e-4 pJ` and `0.224 fJ` all yield `0.000224 pJ`.

The JSON lists the original unit, file digest and cell address for each entry in `candidate_records`. These entries are for inspection only. The validated record count stays zero, and scoring continues to use the publisher validation rules. With no explicit output path, the command writes `data/processed/legacy_candidates.json`.
