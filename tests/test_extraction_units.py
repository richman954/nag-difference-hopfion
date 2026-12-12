"""Synthetic legacy tables can supply candidates for review, never benchmark data."""

import json
from decimal import Decimal

import pytest
from openpyxl import Workbook

from nagdiff import extraction
from nagdiff.hopfion_terms import SEEDED_BARRIER_DATA, load_barrier_table
from nagdiff.legacy_barriers import read_legacy_candidates


@pytest.mark.parametrize("mode", ["strict", "heuristic", "auto"])
def test_equivalent_source_units_through_extraction(tmp_path, mode):
    (tmp_path / "MOESM13.csv").write_text(
        "label,value\n"
        "skyrmion antiskyrmion merge hopfion,2.24e-16 J\n"
        "hopfion collapse,2.24e-4 pJ\n"
    )
    (tmp_path / "MOESM16.csv").write_text("label,barrier [pJ]\nhopfion escape,2\n")
    records = read_legacy_candidates(tmp_path, mode)
    assert [r["state"] for r in records] == list(extraction.TARGETS)
    assert [r["unit"] for r in records] == ["pJ"] * 3
    assert [r["source_unit"] for r in records] == ["J", "pJ", "pJ"]
    assert [r["barrier_pj"] for r in records] == [0.000224, 0.000224, 2]
    assert [Decimal(r["barrier_pj_decimal"]) for r in records] == [
        Decimal("0.000224"), Decimal("0.000224"), Decimal("2")
    ]


@pytest.mark.parametrize("mode", ["strict", "heuristic"])
@pytest.mark.parametrize(
    ("header", "cell"),
    [
        ("value", "2.24e-4"),
        ("barrier (J)", "2.24e-4 pJ"),
        ("energy [J/m³]", "2.24e-4"),
        ("value", "2.24e-4 a.u."),
    ],
)
def test_ambiguous_or_unsupported_units_raise(tmp_path, mode, header, cell):
    (tmp_path / "MOESM16.csv").write_text(
        f"label,{header}\nhopfion escape,{cell}\n", encoding="utf-8"
    )
    with pytest.raises(ValueError, match="unit"):
        read_legacy_candidates(tmp_path, mode)


def test_headerless_keyword_table_accepts_inline_units(tmp_path):
    (tmp_path / "MOESM16.csv").write_text("hopfion escape,2.24e-16 J\n")
    record, = read_legacy_candidates(tmp_path, "heuristic")
    assert record["barrier_pj"] == 0.000224
    assert record["row"] == 1


def test_femtojoule_candidate_uses_publisher_scale(tmp_path):
    (tmp_path / "MOESM16.csv").write_text("label,value\nhopfion escape,0.224 fJ\n")
    record, = read_legacy_candidates(tmp_path, "strict")
    assert record["source_unit"] == "fJ"
    assert Decimal(record["barrier_pj_decimal"]) == Decimal("0.000224")


def test_xlsx_units_follow_each_worksheets_header(tmp_path):
    book = Workbook()
    first = book.active
    first.title = "Merger"
    first["A1"], first["D1"] = "process", "barrier (J)"
    first["A7"], first["D7"] = "skyrmion antiskyrmion merge hopfion", 2.24e-16
    second = book.create_sheet("Collapse")
    second["A1"], second["D1"] = "process", "barrier (pJ)"
    second["A9"], second["D9"] = "hopfion collapse", 2.24e-4
    book.save(tmp_path / "MOESM13.xlsx")
    book.close()

    records = read_legacy_candidates(tmp_path, "heuristic")
    assert [(r["sheet_name"], r["row"], r["column"]) for r in records] == [
        ("Merger", 7, 4), ("Collapse", 9, 4)
    ]
    assert [r["source_unit"] for r in records] == ["J", "pJ"]
    assert [r["barrier_pj"] for r in records] == [0.000224, 0.000224]


def test_labeled_legacy_pair_remains_candidate_only(tmp_path, monkeypatch):
    (tmp_path / "MOESM13.csv").write_text(
        "label,value\n"
        "skyrmion antiskyrmion merge hopfion,1.11e-16 J\n"
        "hopfion collapse,2.22e-4 pJ\n"
    )
    (tmp_path / "MOESM16.csv").write_text("label,barrier [pJ]\nhopfion escape,3.33e-4\n")
    output = tmp_path / "candidates.json"
    monkeypatch.setattr("sys.argv", [
        "extraction", "--legacy-candidates", "--raw", str(tmp_path), "--out", str(output)
    ])
    extraction.main()
    payload = json.loads(output.read_text())
    assert payload["status"] == "candidate_only"
    assert payload["extracted_count"] == 0 and payload["records"] == []
    assert not extraction.is_extraction_validated(payload)
    candidates = payload["candidate_records"]
    assert [r["state"] for r in candidates] == list(extraction.TARGETS)
    assert [r["barrier_pj"] for r in candidates] == [0.000111, 0.000222, 0.000333]

    for mode in ("auto", "strict", "heuristic"):
        assert extraction.extract_barriers_from_raw(tmp_path, mode) == []
        table = load_barrier_table(tmp_path, extraction_mode=mode)
        assert table["mode"] == "fallback" and table["extracted_count"] == 0
        assert [r["barrier_pj"] for r in table["records"]] == [
            seed["barrier_pj"] for seed in SEEDED_BARRIER_DATA
        ]
        assert all(r["provenance_status"] == "raw_moesm_verification_pending" for r in table["records"])


def test_legacy_cli_keeps_default_audit_and_last_good_candidates(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    audit = tmp_path / "data/processed/extracted_barriers.json"
    audit.parent.mkdir(parents=True)
    audit.write_text("publisher audit")
    raw = tmp_path / "MOESM16.csv"
    raw.write_text("label,value (pJ)\nhopfion escape,2\n")
    monkeypatch.setattr("sys.argv", ["extraction", "--legacy-candidates", "--raw", "."])
    extraction.main()
    output = audit.with_name("legacy_candidates.json")
    saved = output.read_bytes()
    assert json.loads(saved)["candidate_records"][0]["barrier_pj"] == 2

    raw.write_text("label,value (pJ)\nhopfion escape,2 J\n")
    with pytest.raises(SystemExit) as error:
        extraction.main()
    assert error.value.code == 2
    assert output.read_bytes() == saved
    assert audit.read_text() == "publisher audit"


def test_explicit_transition_labels_override_reversed_csv_positions(tmp_path):
    (tmp_path / "MOESM13.csv").write_text(
        "label,energy (pJ)\n"
        "hopfion collapse,0.000286\n"
        "skyrmion antiskyrmion merge hopfion,0.000224\n"
    )
    (tmp_path / "MOESM16.csv").write_text("label,energy (pJ)\nhopfion escape,0.000732\n")
    records = read_legacy_candidates(tmp_path)
    assert [(r["row"], r["barrier_pj"]) for r in records] == [
        (3, 0.000224), (2, 0.000286), (2, 0.000732)
    ]
    assert [r["state"] for r in read_legacy_candidates(tmp_path, "strict")] == ["hopfion_escape"]
