"""Rebuild the synthetic vortex figures from the public CSVs with Matplotlib."""

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import PercentFormatter

DATA = Path(__file__).resolve().parents[1] / "data/synthetic/vortex_persistence"
INK, MUTED, GRID = "#102D47", "#4D6582", "#D9E3E8"
TEAL, RUST, INDIGO = "#067665", "#AC4917", "#6251A4"


def read(name):
    with (DATA / name).open(newline="", encoding="utf-8") as source:
        return list(csv.DictReader(source))


def window(rows, times, **match):
    """Require one projected observation per requested simulation time."""
    subset = [r for r in rows if r["mode"] == "project" and int(r["t"]) in times
              and all(r[k] == v for k, v in match.items())]
    subset.sort(key=lambda r: int(r["t"]))
    if [int(r["t"]) for r in subset] != list(times):
        raise ValueError(f"Incomplete or duplicate times for {match}")
    return subset


def save(fig, filename):
    fig.savefig(DATA / filename, dpi=150, facecolor="white",
                metadata={"Software": "Synthetic vortex diagnostics"})
    plt.close(fig)


def overview():
    times = range(48, 61)
    rows = window(read("time.csv"), times, code="C")
    pairs = read("phase_pairs.csv")
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 5.6))
    fig.subplots_adjust(left=.09, right=.95, bottom=.275, top=.65, wspace=.5)
    fig.text(.055, .92, "SYNTHETIC VORTEX RINGS     /     LOCAL PULSE", color=TEAL, weight="bold")
    fig.text(.055, .835, "The local change fades faster than the ring-wide change",
             fontsize=17, family="DejaVu Serif", weight="bold")
    left.set_title("Response remaining in run C", loc="left", pad=21)
    left.axvspan(56, 60, facecolor="#EDF3F5")
    left.set_ylim(-2, 105)
    left.set_yticks([0, 25, 50, 75, 100])
    left.yaxis.set_major_formatter(PercentFormatter(xmax=100))
    left.set_xlim(47.75, 60.28)
    left.set_xticks(times[::2])
    left.grid(axis="y", color=GRID)
    left.set_axisbelow(True)
    for key, color, marker in (("ring", TEAL, "o"), ("local", RUST, "s")):
        left.plot(times, [100 * float(r[key]) for r in rows], color=color,
                  linewidth=2.3, marker=marker, markersize=4)
    left.text(56, 33, "Whole ring", color=TEAL, weight="bold", ha="center")
    left.text(48.12, 6, "Local patch", color=RUST, weight="bold")
    left.set_xlabel("Simulation time", labelpad=8)

    right.set_title("C minus E over times 56–60", loc="left", pad=21)
    right.axvline(0, color=MUTED, linewidth=1)
    right.set_xlim(-.046, .076)
    right.set_ylim(-.47, 1.5)
    right.set_yticks([1, 0], ["Original", "Finer"])
    right.set_xticks([-.04, 0, .04], ["−0.04", "0", "+0.04"])
    right.set_xlabel("Whole-ring difference in percentage points", labelpad=8)
    for pair, y in (("C-E", 1), ("Cf-Ef", 0)):
        row, = (r for r in pairs if r["pair"] == pair)
        if row["zero"] + "-" + row["one"] != pair:
            raise ValueError(f"Phase labels changed for {pair}")
        delta = float(row["ring_zero_minus_one_pp"])
        right.plot([0, delta], [y, y], linewidth=3, color=INDIGO)
        right.plot(delta, y, "o", markersize=8, color=INDIGO)
        right.text(delta, y + .17, f"{delta:+.4f}".replace("-", "−"),
                   ha="center", color=INDIGO, weight="bold", fontsize=11)
    fig.text(.055, .123, "Each region starts at 100% of its own response. Shading marks the averaging window.",
             color=MUTED)
    fig.text(.055, .065, "The exploratory phase comparison finds no loop in C and one in E. The density test leaves E unresolved.",
             color=INK)
    save(fig, "overview.png")


def cancellation():
    rows = read("field_split.csv")
    times = range(56, 61)
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 8.25))
    fig.subplots_adjust(left=.105, right=.955, bottom=.18, top=.74, wspace=.23, hspace=.33)
    fig.text(.06, .95, "SYNTHETIC VORTEX RINGS     /     FINER GRID", color=TEAL, weight="bold")
    fig.text(.06, .88, "Opposing responses appear with both outcomes",
             fontsize=17, weight="bold", family="DejaVu Serif")
    series = [
        ("near_signed", "Near the ring only", RUST, "s"),
        ("far_signed", "Farther field only", INDIGO, "^"),
        ("full_signed", "Full disturbance", TEAL, "o"),
    ]
    for col, (case, label) in enumerate((("Cf", "Loop absent"), ("Gf", "Loop returned"))):
        axes[0, col].set_title(f"{case}  /  {label}", loc="left", pad=12)
        for i, (region, name) in enumerate((("local", "Original patch"), ("opposite", "Opposite patch"))):
            ax = axes[i, col]
            patch = window(rows, times, case=case, region=region)
            ax.grid(axis="y", color=GRID)
            ax.axhline(0, color=MUTED, linewidth=1)
            ax.set_axisbelow(True)
            for key, title, color, marker in series:
                ax.plot(times, [1000 * float(r[key]) for r in patch], label=title,
                        color=color, marker=marker, markersize=4, linewidth=2)
            ax.set_xticks(times)
            ax.set_ylim((-3, 3.65) if i == 0 else (-1.25, 1.25))
            if col == 0:
                ax.set_ylabel(name, labelpad=10)
            if i == 1:
                ax.set_xlabel("Simulation time", labelpad=7)
    axes[0, 0].legend(loc="center", bbox_to_anchor=(.5, .816), bbox_transform=fig.transFigure,
                      ncol=3, frameon=False)
    fig.text(.06, .097, "Each curve shows 1,000 × the mean signed log ratio of J over nine sites relative to the same unprobed run.")
    fig.text(.06, .054, "At time 52, two copies kept complementary parts of the field disturbance. The rows use different scales.",
             color=MUTED)
    save(fig, "cancellation.png")


if __name__ == "__main__":
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10.5, "text.color": INK,
        "axes.titlecolor": INK, "axes.titleweight": "bold", "axes.labelcolor": MUTED,
        "axes.edgecolor": GRID, "axes.spines.top": False, "axes.spines.left": False,
        "axes.spines.right": False, "xtick.color": MUTED, "ytick.color": MUTED,
        "xtick.major.size": 0, "ytick.major.size": 0,
    })
    overview()
    cancellation()
