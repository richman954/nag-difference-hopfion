"""Replay the public diagnostics without reading a report or running a PDE solver."""

import math
from statistics import fmean

import pytest

from nagdiff import vortex_persistence as vp


def read(name):
    return list(vp.rows(vp.DATA / name))


@pytest.fixture(scope="module")
def replay():
    return vp.replay()


@pytest.fixture(scope="module")
def endpoints():
    return vp.series(vp.DATA / "endpoints.csv", range(130, 141))


def test_frozen_main_comparisons_and_known_reference(replay):
    assigned = replay["assigned"]
    extension = replay["known_reference_extension"]
    assert len(assigned) == 12 and set(extension) == {"G-M", "Gf-Mf"}
    assert len(read("pairs.csv")) == 14
    for row in read("pairs.csv"):
        group = assigned if row["group"] == "assigned" else extension
        item = group[row["pair"]]
        assert item["matched"] == bool(int(row["matched"]))
        assert item["outcomes"] == [row["first_outcome"], row["second_outcome"]]
        assert item["delta_pp"] == pytest.approx(float(row["delta_pp"]), abs=1e-10)
        assert item["eligible"] == bool(int(row["eligible"]))
    assert sum(v["matched"] for v in assigned.values()) == 10
    assert not any(v["eligible"] for v in assigned.values())
    assert replay["rank_reversals"] == ["E-F", "G-H", "K-L"]
    assert all(g == {"matched_among_66": 17, "matched_opposite": 0}
               for g in replay["retrospective"].values())


def test_run_metrics_at_both_resolutions(endpoints):
    scores, _ = vp.early_comparisons(vp.DATA)
    archived = read("runs.csv")
    assert len(archived) == len(scores) == 26
    assert {r["code"] for r in archived} == scores.keys()
    for row in archived:
        code = row["code"]
        assert vp.classify(endpoints[code]) == row["verdict"]
        for k, value in scores[code].items():
            if k != "induced":
                assert value == pytest.approx(float(row[k]), abs=1e-10)


def test_regions_signed_cancellation_and_full_five_sample_window():
    frames = [dict(code="A", t=t, **{f"s{i}": 0 for i in range(240)}) for t in range(48, 61)]
    # Index 239 wraps into the nine-site patch. Index 5 sits just outside.
    frames[0].update(s239=2, s5=8)
    for r in frames[-5:]:
        r.update(s239=1, s5=-1)
    frames[-1].update(s239=2, s5=-2)
    score = vp.persistence(frames)
    assert score["local"] == pytest.approx(.6)
    assert score["ring"] == pytest.approx(.24)
    assert score["outside"] == pytest.approx(.12)
    assert score["net_to_absolute"] == 0
    assert score["effective_late"] == pytest.approx(2)
    with pytest.raises(ValueError, match="48 through 60"):
        vp.persistence(frames + [dict(frames[-1], t=61)])
    frames[0]["s239"] = 0
    with pytest.raises(ValueError, match="normalization"):
        vp.persistence(frames)
    frames[0]["s239"] = math.nan
    with pytest.raises(ValueError, match="finite"):
        vp.persistence(frames)


def test_detector_requires_all_checks_and_a_gap(endpoints):
    assert vp.classify(endpoints["A"]) == "return"
    assert vp.classify(endpoints["B"]) == "absent"
    for case, field, value in (("A", "agree", "0"), ("A", "max_distance", "2"),
                              ("B", "open", "0"), ("B", "cycles", "1")):
        tail = endpoints[case]
        assert vp.classify([dict(tail[0], **{field: value}), *tail[1:]]) == "uncertain"
    for key in ("pre_gap", "integer_gap"):
        assert vp.classify([dict(r, **{key: "0"}) for r in endpoints["B"]]) == "uncertain"
    with pytest.raises(ValueError, match="eleven"):
        vp.classify(endpoints["E"][1:])
    assert vp.classify(endpoints["K"]) == "uncertain"  # Multiple loops
    assert vp.classify(endpoints["I"]) == "return"
    assert vp.classify(endpoints["If"]) == "uncertain"  # Ten of eleven


def test_phase_only_sensitivity_never_relabels_the_primary_endpoint(replay, endpoints):
    phase = replay["phase_only_zero_minus_one_pp"]
    expected = {r["pair"]: float(r["ring_zero_minus_one_pp"]) for r in read("phase_pairs.csv")}
    assert phase == pytest.approx(expected, abs=1e-10)
    assert phase["C-E"] < 0 < phase["Cf-Ef"]
    for name in ("E", "Ef"):
        tail = endpoints[name]
        assert sum(r["status"] == "tube" for r in tail) == 7
        assert vp.classify(tail) == "uncertain"


def test_spatial_masks_and_grid_contrasts(replay):
    metrics = replay["split_by_case_region_outer"]
    assert len(metrics) == len(read("split.csv")) == 12
    for row in read("split.csv"):
        actual = metrics["/".join(row[k] for k in ("case", "region", "outer"))]
        for k, v in actual.items():
            assert v == pytest.approx(float(row[k]), abs=1e-10)
    assert metrics["C/local/4"]["error_sum"] > .1
    assert metrics["Cf/local/4"]["error_sum"] < .03
    assert metrics["C/opposite/5"]["error_far"] > 1
    for case in ("C", "Cf", "G", "Gf"):
        assert metrics[f"{case}/local/4"]["alignment_near_far"] < -.999
        assert metrics[f"{case}/opposite/4"]["error_sum"] < .01


def test_plotted_data_come_from_public_site_measurements():
    signals = vp.series(vp.DATA / "signed.csv.gz", range(48, 61))
    for row in read("time.csv"):
        def mass(index, positions):
            frame = signals[row["code"]][index]
            return sum(abs(float(frame[f"s{i}"])) for i in positions)
        for k, sites in (("local", [*range(5), *range(236, 240)]), ("ring", range(240))):
            expected = mass(int(row["t"])-48, sites) / mass(0, sites)
            assert float(row[k]) == pytest.approx(expected, abs=1e-12)
    sites = read("split_sites.csv")
    for row in read("field_split.csv"):
        selected = [s for s in sites if s["outer"] == "4"
                    and all(s[k] == row[k] for k in ("case", "region", "t"))]
        assert len(selected) == 9
        for part in ("full", "near", "far"):
            assert fmean(float(s[part]) for s in selected) == pytest.approx(
                float(row[part + "_signed"]), abs=1e-12)
