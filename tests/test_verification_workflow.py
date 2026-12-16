"""Exercise the public CLI and replay checks with temporary, generated inputs."""

import json
import os
from pathlib import Path
import subprocess
import sys

from nagdiff import extraction
from test_barrier_workbooks import FILES, make_example


ROOT = Path(__file__).resolve().parents[1]


def run_cli(workdir, output, *options):
    # Use a fresh interpreter, with even the default output path confined to tmp_path.
    return subprocess.run(
        [sys.executable, "-m", "nagdiff.extraction", "--raw", "inputs", "--out", output, *options],
        cwd=workdir,
        env={**os.environ, "PYTHONPATH": str(ROOT)},
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )


def test_successful_command_can_leave_validation_pending(tmp_path):
    (tmp_path / "inputs").mkdir()
    out = tmp_path / "result.json"
    run = run_cli(tmp_path, out)
    assert run.returncode == 0, run.stderr
    result = json.loads(out.read_text(encoding="utf-8"))
    assert result["status"] == "pending"
    assert result["records"] == [] and result["extracted_count"] == 0
    assert result["reason"]
    assert not extraction.is_extraction_validated(result)


def test_failed_retry_preserves_previous_output_and_clean_replay(tmp_path):
    manifest = make_example(tmp_path / "inputs")
    spec = tmp_path / "mapping.json"
    spec.write_text(json.dumps(manifest), encoding="utf-8")
    options = ("--candidate-manifest", spec.name)
    original = tmp_path / "first.json"
    first = run_cli(tmp_path, original, *options)
    assert first.returncode == 0, first.stderr
    saved = original.read_bytes()
    result = json.loads(saved)
    assert result["status"] == "candidate_only"
    assert result["candidate_records"]
    assert not extraction.is_extraction_validated(result)

    # A failed attempt may leave a readable file from an earlier run.
    spec.write_text("{", encoding="utf-8")
    retry = run_cli(tmp_path, original, *options)
    assert retry.returncode == 2
    assert "Cannot read manifest" in retry.stderr
    assert original.read_bytes() == saved

    spec.write_text(json.dumps(manifest), encoding="utf-8")
    replay = tmp_path / "replay.json"
    repaired = run_cli(tmp_path, replay, *options)
    assert repaired.returncode == 0, repaired.stderr
    assert replay.read_bytes() == saved


def test_revalidation_uses_current_source_bytes(tmp_path, monkeypatch):
    inputs = tmp_path / "inputs"
    manifest = make_example(inputs)
    # Confine approval of this synthetic fixture to the current test.
    monkeypatch.setattr(extraction, "_APPROVED_MANIFEST_JSON", json.dumps(manifest))
    out = tmp_path / "snapshot.json"
    extraction.write_extraction_artifact(inputs, out)
    snapshot = json.loads(out.read_text(encoding="utf-8"))
    assert extraction.is_extraction_validated(snapshot)

    source = inputs / next(iter(FILES.values()))
    original = source.read_bytes()
    source.write_bytes(original + b"changed")
    assert not extraction.is_extraction_validated(snapshot)
    source.write_bytes(original)
    assert extraction.is_extraction_validated(snapshot)
