# Verifying a change from a clean start

Use this workflow when reviewing a notebook, fixing a bug or checking an exported
result. A command can exit successfully while validation is still pending.
A readable output can also survive a failed retry. Check the attempt that
produced the result before using it.

## Establish the baseline

From the repository root, use the [quick start](../README.md#quick-start) to
install dependencies. Record the revision, Python version and any existing
changes. Run the tests before editing.

```sh
git rev-parse HEAD
git status --short
python --version
python -m pytest
```

Choose an observable result, its units and a tolerance before running the
change. For a bug, add a focused case that fails for the intended reason on
the old code. Keep that expectation when making the fix. If inputs need
units, specify them explicitly and exercise a missing-unit case.

## Keep an attempt history

Give each fresh run its own identifier. Keep the same step name for retries.
Append the command or cell, input identity, expected result, observation,
exit status when applicable, and check outcome. Keep local logs and input
copies outside the tracked tree. Here is a synthetic example.

| Run | Step | Expected | Observed | Outcome |
| --- | --- | --- | --- | --- |
| A | Read mapping | Valid JSON | Incomplete JSON | Failed |
| A | Compare exports | Current output | No output from this attempt | Blocked |
| A | Read mapping | Valid JSON | Repaired JSON parsed | Passed |
| A | Compare exports | Same bytes | Byte comparison matched | Passed |
| B | Replay | Same bytes in a new directory | Byte comparison matched | Passed |

Use the latest attempt for each prerequisite in the current run. After a
failure, retain earlier results for diagnosis and pause dependent steps.
After a correction, rerun the dependent checks in order. Independent checks
can continue. When inputs change, verify their contents again, even if the
filenames stay the same.

## Choose the appropriate replay

- **Interactive notebook.** Run one cell, compare its actual output with the
  expectation, then use the verified result in the next cell.
- **Automated notebook.** Start a fresh kernel, run the cells in order and
  save the executed copy separately. Identify a plain Python replay explicitly
  if the notebook uses ordinary Python and a kernel is unavailable. Kernel
  features still need a native run.
- **Command-line workflow.** Start a new process with the same declared
  inputs and a new output path. Check both the exit code and the output's
  validation status. Compare bytes for deterministic outputs or compare the
  agreed numerical quantities and tolerances.

Record which inputs were generated, supplied or reused. Repeating an analysis
on saved files verifies that analysis. Verifying input generation requires
running the upstream steps as well. Keep synthetic examples clearly labeled.

## Run the workflow tests

```sh
python -m pytest tests/test_verification_workflow.py
python -m pytest
git diff --check
git status --short
```

The [workflow tests](../tests/test_verification_workflow.py) use temporary
directories and generated inputs. They check three cases in the existing
command-line and validation interfaces.

1. With an empty input directory, the process exits successfully and records
   a pending result with zero validated records.
2. A malformed mapping causes a failed retry and leaves the earlier export
   intact. Repairing the mapping and replaying in a fresh process produces
   identical bytes at a new path. The output remains a candidate.
3. Changing source bytes invalidates a previously accepted snapshot. Restoring
   the original bytes allows the same snapshot to validate again.

Before submitting, inspect the diff and any new files. Include the baseline,
focused and full test results, the replay method, and any blocked checks in
the review. Keep credentials, correspondence and local run artifacts private.
