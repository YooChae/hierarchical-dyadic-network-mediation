import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator, MultipleLocator
import numpy as np
import pandas as pd

RECENS = Path("results", "recens")
SIMULATION = Path("results", "simulation")
TABLES = Path("results", "tables")
OUTPUT = Path("results", "figures")
BLUE, RED, INK, GRAY = "#25689B", "#B4383D", "#24282D", "#6D737A"
LIGHT = "#E8EBEE"
CAT = ["Lost", "None", "New", "Kept"]
CAT_COLORS = ["#A84721", "#D8DCE0", "#4D9DCA", "#245C8C"]
EXPOSURE = ["Non-deskmates", "Deskmates"]
EXPOSURE_COLORS = ["#C5CBD1", BLUE]
SCHOOLS = [(1, 1, "S2"), (2, 5, "S3"), (6, 9, "S5"), (10, 12, "S7")]
CLASSES = [f"Class {k:02d}" for k in range(1, 13)]
EFFECTS = {"NDE0": "NDE(0)", "NIE1": "NIE(1)", "TE": "TE"}
PROFILES = {
    "balanced": ("Balanced", "#24669A", "o"),
    "minus1_heavy": ("Lost", "#AD481F", "s"),
    "zero_heavy": ("None", "#237C68", "^"),
    "plus1_heavy": ("New", "#875387", "D"),
    "plus2_heavy": ("Kept", "#4B5158", "v"),
}
TARGETS = [5, 15, 30, 50, 70, 90]
TARGET_COLORS = ["#133E68", "#327AB1", "#137867", "#946B10", "#C84A28", "#8E447C"]
TARGET_STYLES = ["-", "--", "-.", "-", "--", ":"]
RHO_LABEL = r"Mediator–outcome disturbance correlation ($\rho$)"
TARGET_LABEL = "Target mean additional-zero probability (%)"
BASE_SIZE = (5.2, 3.45)
DPI = 600

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 11,
    "font.weight": "normal",
    "mathtext.fontset": "dejavusans",
    "axes.labelsize": 12,
    "axes.labelcolor": INK,
    "axes.edgecolor": "#777E85",
    "axes.linewidth": .65,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.axisbelow": True,
    "axes.labelpad": 5,
    "xtick.color": INK,
    "ytick.color": INK,
    "xtick.labelsize": 11,
    "ytick.labelsize": 11,
    "legend.fontsize": 10.5,
    "legend.title_fontsize": 10.5,
    "legend.frameon": False,
    "text.color": INK,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
})


def panel(size=BASE_SIZE, left=.17, right=.955, bottom=.19, top=.955, grid="y"):
    fig, ax = plt.subplots(figsize=size)
    fig.subplots_adjust(left=left, right=right, bottom=bottom, top=top)
    ax.tick_params(length=3, width=.65, pad=3)
    if grid:
        ax.grid(axis=grid, color=LIGHT, linewidth=.55)
    return fig, ax


def destination(section, number, name):
    stem = f"fig{number:02d}" if section == "main" else f"figS{number:02d}"
    path = OUTPUT / section / stem / (name + ".png")
    path.parent.mkdir(exist_ok=True, parents=True)
    return path


def write_panel(fig, section, number, name):
    fig.savefig(destination(section, number, name), dpi=DPI, bbox_inches="tight")
    plt.close(fig)


def hline(ax):
    ax.axhline(0, linewidth=.85, linestyle="--", color="#6F757B", zorder=1)


def school_x(ax, start=1, upper=False):
    mapping = {k: start + k - 1 for k in range(1, 13)}
    if upper:
        ticks = list(range(13))
        labels = ["U", *[f"{k:02d}" for k in range(1, 13)]]
    else:
        ticks = list(mapping.values())
        labels = [f"{k:02d}" for k in range(1, 13)]
    ax.set_xticks(ticks, labels)
    ax.set_xlim(ticks[0] - .53, ticks[-1] + .53)
    if upper:
        ax.axvline(.5, color="#C4CAD0", linewidth=.75, linestyle=":")
    trans = ax.get_xaxis_transform()
    for i, (lo, hi, label) in enumerate(SCHOOLS):
        l, r = mapping[lo] - .34, mapping[hi] + .34
        ax.plot([l, r], [-.115, -.115], color="#A7AEB5", lw=.7,
                transform=trans, clip_on=False)
        ax.text((l+r)/2, -.135, label, transform=trans, va="top", ha="center",
                fontsize=10, color=GRAY, clip_on=False)
        if i:
            ax.axvline(mapping[lo] - .5, color="#DFE3E7", linewidth=.65)
    ax.set_xlabel("Classroom index")
    ax.xaxis.set_label_coords(.5, -.253)


def school_y(ax):
    ax.set_yticks(range(1, 13), [f"{k:02d}" for k in range(1, 13)])
    ax.set_ylim(12.57, .43)
    trans = ax.get_yaxis_transform()
    for i, (lo, hi, name) in enumerate(SCHOOLS):
        ax.plot([-.103, -.103], [lo-.32, hi+.32], lw=.72, color="#A7AEB5",
                transform=trans, clip_on=False)
        ax.text(-.15, (lo+hi)/2, name, transform=trans, ha="center", va="center",
                fontsize=10, color=GRAY, clip_on=False)
        if i:
            ax.axhline(lo-.5, color="#DFE3E7", linewidth=.65)
    ax.set_ylabel("Classroom index")
    ax.yaxis.set_label_coords(-.215, .5)


def padded_limits(values, frac=.055):
    low, high = np.min(values), np.max(values)
    pad = frac * (high - low)
    return low - pad, high + pad


def line_handle(label, color=INK, marker=None, linestyle="-", open_marker=False):
    return Line2D([], [], label=label, color=color, marker=marker, linestyle=linestyle,
                  markersize=6.1, linewidth=1.25,
                  markerfacecolor="white" if open_marker else color, markeredgewidth=1.0)


def panel_legend(ax, handles, cols, title=None):
    ax.legend(handles=handles, loc="lower center", bbox_to_anchor=(.5, 1),
              ncols=cols, title=title)


def load_effect_stats():
    datasets = {
        variant: pd.read_csv(RECENS / variant / "figure_stats.csv")
        for variant in ("primary", "swapped")
    }
    pooled = pd.concat(datasets.values())
    limits = {
        quantity: padded_limits(np.r_[stats.lower, stats.upper, 0], .078)
        for quantity, stats in pooled.groupby("quantity")
    }
    return datasets, limits


def empirical_panels():
    datasets, limits = load_effect_stats()
    specs = {
        "delta": ("delta", r"Exposure-related shift ($\delta$)"),
        "theta_m": ("theta_m", "Mediator–outcome\n" + r"coefficient ($\theta_M$)"),
        **{q: (q.lower(), f"{label} (pp)") for q, label in EFFECTS.items()},
    }
    handles = [
        line_handle("Upper level", marker="^", linestyle="none"),
        line_handle("Classroom", marker="o", linestyle="none"),
        line_handle("Includes zero", BLUE),
        line_handle("Excludes zero", RED),
    ]
    for variant, section, number in [("primary", "main", 4), ("swapped", "supplementary", 6)]:
        for q, (name, label) in specs.items():
            stats = datasets[variant].query("quantity == @q").set_index("group").loc[["Upper", *CLASSES]]
            color = np.where((stats.lower > 0) | (stats.upper < 0), RED, BLUE)
            fig, ax = panel(left=.20, bottom=.295)
            hline(ax)
            x = np.arange(13)
            ax.vlines(x, stats.lower, stats.upper, colors=color, lw=1.30, zorder=3)
            for group, marker, marker_size in [([0], "^", 41), (x[1:], "o", 24)]:
                ax.scatter(x[group], stats["mean"].to_numpy()[group], c=color[group], marker=marker,
                           s=marker_size, edgecolors="white", linewidth=.46, zorder=4)
            school_x(ax, upper=True)
            ax.set(ylabel=label, ylim=limits[q])
            ax.yaxis.set_major_locator(MaxNLocator(6))
            panel_legend(ax, handles, cols=2)
            write_panel(fig, section, number, name)


def observed_and_support():
    sample = pd.read_csv(RECENS / "class_summary.csv")
    patterns = pd.read_csv(RECENS / "observed_patterns.csv")
    pooled = patterns.groupby("exposure", sort=True).sum(numeric_only=True)
    fields = ["d_m1", "d_0", "d_1", "d_2"]
    observed = 100 * pooled[fields].div(pooled.network_n, axis=0).to_numpy()
    np.testing.assert_allclose(observed.sum(axis=1), [100, 100], atol=1e-13)
    assert pooled.network_n.tolist() == [2055, 390]
    assert pooled.risk_n.tolist() == [968, 157]
    assert pooled.events.tolist() == [316, 73]
    assert sample.class_index.tolist() == list(range(1, 13))
    for lo, hi, school in SCHOOLS:
        assert sample.school_id.iloc[lo-1:hi].eq(int(school[1:])).all()
    panel_size = (6.6, 2.75)
    fig, ax = panel(size=panel_size, left=.22, bottom=.235, grid="x")
    left = np.zeros(2)
    for cat, color, values in zip(CAT, CAT_COLORS, observed.T):
        ax.barh([0, 1], values, left=left, color=color, edgecolor="white", linewidth=.7, height=.46)
        for y, v in enumerate(values):
            if v >= 9:
                labelcolor = "white" if cat in ("Lost", "Kept") else INK
                ax.text(left[y]+v/2, y, f"{v:.2f}", va="center", ha="center", color=labelcolor, fontsize=9.2)
        left += values
    ax.set(xlim=(0, 100), ylim=(1.58, -.58), xlabel="Friendship transition proportion (%)")
    ax.set_yticks([0, 1], [f"{group}\n(n = {n:,})" for group, n in zip(EXPOSURE, pooled.network_n)])
    ax.xaxis.set_major_locator(MultipleLocator(20))
    panel_legend(ax, [Patch(facecolor=c, label=k) for k, c in zip(CAT, CAT_COLORS)], cols=4)
    write_panel(fig, "main", 2, "observed_friendship_transitions")

    fig, ax = panel(size=panel_size, left=.22, bottom=.235, grid="x")
    drinking = 100 * pooled.events / pooled.risk_n
    ax.barh([0, 1], drinking, height=.46, color=EXPOSURE_COLORS)
    for y, (value, ev, n) in enumerate(zip(drinking, pooled.events, pooled.risk_n)):
        ax.text(value+1.5, y, f"{value:.2f}% ({ev}/{n})", va="center", fontsize=10)
    ax.set(xlim=(0, 75), ylim=(1.58, -.58), xlabel="Joint-drinking proportion (%)")
    ax.set_yticks([0, 1], EXPOSURE)
    ax.xaxis.set_major_locator(MultipleLocator(15))
    write_panel(fig, "main", 2, "observed_w2_joint_drinking")

    pos = sample.class_index.to_numpy()
    horizontal_size = (5.65, 4.8)
    fig, ax = panel(size=horizontal_size, left=.235, bottom=.145, grid="x")
    ax.barh(pos, sample.untreated, color=EXPOSURE_COLORS[0], height=.5, linewidth=0)
    ax.barh(pos, sample.treated, left=sample.untreated, color=EXPOSURE_COLORS[1], height=.5, linewidth=0)
    ax.set(xlabel="Number of eligible outcome dyads", xlim=(0, 162))
    ax.xaxis.set_major_locator(MultipleLocator(40))
    school_y(ax)
    panel_legend(ax, [Patch(facecolor=c, label=k) for k, c in zip(EXPOSURE, EXPOSURE_COLORS)], cols=2)
    write_panel(fig, "supplementary", 1, "exposure_support")

    fig, ax = panel(size=horizontal_size, left=.235, bottom=.145, grid="x")
    for i, (denom, marker, offset) in enumerate([("untreated", "s", .15), ("treated", "o", -.15)]):
        ax.scatter(100 * sample[f"{denom}_events"] / sample[denom], pos + offset,
                   marker=marker, c=EXPOSURE_COLORS[i], s=31, edgecolors=INK if i == 0 else "white",
                   linewidth=.45, zorder=3)
    ax.set(xlim=(0, 100), xlabel="Observed W2 joint-drinking proportion (%)")
    ax.xaxis.set_major_locator(MultipleLocator(20))
    school_y(ax)
    panel_legend(ax, [
        line_handle(EXPOSURE[0], EXPOSURE_COLORS[0], marker="s", linestyle="none"),
        line_handle(EXPOSURE[1], BLUE, marker="o", linestyle="none"),
    ], cols=2)
    write_panel(fig, "supplementary", 1, "observed_joint_drinking")

    fig, ax = panel(size=(5.65, 3.55), left=.205, bottom=.19, grid="x")
    counts = sample[fields].sum()
    prop = 100 * counts / sample.network_dyads.sum()
    assert counts.to_list() == [311, 1409, 222, 503]
    ax.barh(range(4), prop, height=.52, color=CAT_COLORS)
    for y, (p, n) in enumerate(zip(prop, counts)):
        ax.text(p+1.3, y, f"{p:.2f}% (n = {n:,})", va="center", fontsize=10)
    ax.set(xlim=(0, 85), ylim=(3.55, -.55), xlabel="Friendship transition proportion (%)",
           ylabel="Friendship transition", yticks=range(4), yticklabels=CAT)
    ax.xaxis.set_major_locator(MultipleLocator(20))
    write_panel(fig, "supplementary", 2, "friendship_transition_distribution")


def observed_handle():
    return line_handle("Observed", INK, marker="s", linestyle="none", open_marker=True)


def ppc_panels():
    ppc = pd.read_csv(RECENS / "network_ppc.csv")
    stats = ["prop_m1", "prop_0", "prop_1", "prop_2"]
    ppc = ppc[ppc.statistic.isin(stats)]
    assert ppc.groupby("statistic").size().to_dict() == dict.fromkeys(stats, 12)
    limits = (0, max(72, np.ceil(ppc.upper_95.max() * 20) * 5))
    handles = [observed_handle(), line_handle("Predicted", BLUE, marker="o")]
    for key, cat in zip(stats, CAT):
        data = ppc[ppc.statistic.eq(key)].sort_values("class")
        fig, ax = panel(left=.18, bottom=.295)
        x = data["class"].to_numpy()
        ax.vlines(x+.15, 100*data.lower_95, 100*data.upper_95, color=BLUE, linewidth=1.3, zorder=3)
        ax.scatter(x+.15, 100*data.posterior_mean, c=BLUE, s=26, zorder=4)
        ax.scatter(x-.15, 100*data.observed, edgecolors=INK, facecolors="white",
                   marker="s", linewidth=1, s=30, zorder=5)
        school_x(ax)
        ax.set(ylim=limits, ylabel=f"{cat} proportion (%)")
        ax.yaxis.set_major_locator(MultipleLocator(20))
        panel_legend(ax, handles, cols=2)
        write_panel(fig, "main", 5, f"{cat.lower()}_proportion")

    none = pd.read_csv(RECENS / "none_ppc_comparison.csv")
    models = [("Common intercept", "#A84721", "D", -.18), ("Classroom-specific intercept", BLUE, "o", .18)]
    fig, ax = panel(size=(5.65, 4.8), left=.235, bottom=.145, grid="x")
    for model, color, marker, offset in models:
        data = none[none.model.eq(model)].set_index("class").loc[CLASSES]
        y = np.arange(1, 13) + offset
        ax.hlines(y, 100*data.predictive_lower, 100*data.predictive_upper, color=color, lw=1.28, zorder=3)
        ax.scatter(100*data.predicted_mean, y, color=color, marker=marker, s=29, zorder=4)
    ax.scatter(100*data.observed, np.arange(1, 13), facecolors="white", edgecolors=INK,
               marker="s", linewidth=1, s=32, zorder=5)
    school_y(ax)
    ax.set(xlim=(0, 100), xlabel="None proportion (%)")
    ax.xaxis.set_major_locator(MultipleLocator(20))
    panel_legend(ax, [observed_handle(), *[line_handle(m, c, marker=k) for m, c, k, _ in models]],
                 cols=2)
    write_panel(fig, "supplementary", 3, "none_ppc_by_intercept")

    outcome = pd.read_csv(RECENS / "primary" / "outcome_ppc.csv")
    specs = [
        ("Classroom", "joint_drinking_by_classroom", CLASSES, None, "Classroom index"),
        ("Exposure", "joint_drinking_by_exposure", ["Unexposed", "Exposed"], EXPOSURE, "Exposure"),
        ("Friendship transition", "joint_drinking_by_friendship_transition", CAT, CAT, "Friendship transition"),
    ]
    assert outcome.n_replicates.eq(10000).all()
    for key, name, groups, labels, y_label in specs:
        data = outcome[outcome.group_type.eq(key)].set_index("group").loc[groups]
        pos = np.arange(1, len(data)+1)
        fig, ax = panel(size=(5.65, 4.8), left=.27, bottom=.145, grid="x")
        ax.hlines(pos+.14, 100*data.predictive_lower, 100*data.predictive_upper, color=BLUE, lw=1.3, zorder=3)
        ax.scatter(100*data.predicted_mean, pos+.14, c=BLUE, s=27, zorder=4)
        ax.scatter(100*data.observed_rate, pos-.14, facecolors="white", edgecolors=INK,
                   marker="s", linewidth=1, s=31, zorder=5)
        ax.set(xlim=(0, 100), xlabel="Joint-drinking proportion (%)")
        ax.xaxis.set_major_locator(MultipleLocator(20))
        if key == "Classroom":
            school_y(ax)
        else:
            ax.set(yticks=pos, yticklabels=labels, ylabel=y_label, ylim=(len(data)+.6, .4))
        panel_legend(ax, handles, cols=2)
        write_panel(fig, "supplementary", 4, name)


def rho_panels():
    upper = pd.read_csv(RECENS / "primary" / "upper_rho.csv")
    for col in ("mean", "lower", "upper"):
        upper[col] *= 100
    equal = pd.read_csv(RECENS / "primary" / "equal_class_rho.csv")
    for col in ("mean", "lower", "upper"):
        equal[col] = equal[f"{col}_integrated"]
    pooled = pd.concat([upper, equal]).query("effect in @EFFECTS")
    limits = padded_limits(np.r_[pooled.lower, pooled.upper, 0], .055)
    for frame, section, number, label in [(upper, "main", 6, "Upper-level"), (equal, "supplementary", 5, "Equal-class")]:
        for effect, display in EFFECTS.items():
            data = frame[frame.effect.eq(effect)].sort_values("rho")
            assert len(data) == 19
            fig, ax = panel(left=.17, bottom=.22)
            hline(ax)
            ax.axvline(0, lw=.85, color="#787E84", ls=":", zorder=1)
            ax.fill_between(data.rho.to_numpy(), data.lower.to_numpy(), data.upper.to_numpy(),
                            color=BLUE, alpha=.17, linewidth=0, zorder=2)
            ax.plot(data.rho, data["mean"], color=BLUE, lw=1.45, zorder=3)
            ax.set(xlim=(-.94,.94), ylim=limits, xticks=[-.9,-.6,-.3,0,.3,.6,.9],
                   xlabel=RHO_LABEL, ylabel=f"{label} {display} (pp)")
            ax.yaxis.set_major_locator(MaxNLocator(6))
            write_panel(fig, section, number, effect.lower())


def simulations():
    metrics = pd.read_csv(SIMULATION / "metrics.csv")
    metrics = metrics[metrics.effect.isin(["NDE0", "NIE1"])].copy()
    assert len(metrics) == 60
    metrics["target_percent"] = metrics.zi_target.mul(100).round().astype(int)
    specs = [
        (7, "NDE0", "coverage", "nde0_coverage", "NDE(0) coverage (%)"),
        (7, "NIE1", "coverage", "nie1_coverage", "NIE(1) coverage (%)"),
        (8, "NIE1", "mean_bias", "nie1_bias", "NIE(1) bias (pp)"),
        (8, "NIE1", "rmse", "nie1_rmse", "NIE(1) RMSE (pp)"),
        (8, "NIE1", "mean_interval_width", "nie1_mean_hpd_width", "Mean 95% HPD\ninterval width (pp)"),
    ]
    handles = [line_handle(label, color, marker=mk) for label, color, mk in PROFILES.values()]
    for number, effect, quantity, name, y_label in specs:
        fig, ax = panel(left=.19, bottom=.22)
        for profile, (_, color, marker) in PROFILES.items():
            data = metrics[metrics.effect.eq(effect) & metrics.profile.eq(profile)].sort_values("target_percent")
            assert data.target_percent.to_list() == TARGETS
            assert data.n_replications.eq(100).all()
            x = data.target_percent.to_numpy()
            y = 100 * data[quantity].to_numpy()
            if quantity == "coverage":
                lo = 100 * data.coverage_lower.to_numpy()
                hi = 100 * data.coverage_upper.to_numpy()
                ax.errorbar(x, y, yerr=np.vstack([y-lo, hi-y]), color=color, marker=marker,
                            linestyle="-", lw=1.22, markersize=5.0, capsize=2.3, elinewidth=.85,
                            markeredgecolor="white", markeredgewidth=.35, zorder=3)
            else:
                ax.plot(x, y, color=color, marker=marker, lw=1.28, markersize=5.2,
                        markeredgecolor="white", markeredgewidth=.35, zorder=3)
        ax.set(xlim=(.6, 94.4), xticks=TARGETS, xlabel=TARGET_LABEL, ylabel=y_label)
        if quantity == "coverage":
            ax.axhline(95, lw=.9, ls="--", color=GRAY, zorder=1)
            ax.set_ylim(69, 101)
            ax.yaxis.set_major_locator(MultipleLocator(5))
        else:
            if quantity == "mean_bias":
                hline(ax)
            ax.margins(y=.105)
            ax.yaxis.set_major_locator(MaxNLocator(6))
        panel_legend(ax, handles, cols=3, title="Ordinary-component profile")
        write_panel(fig, "main", number, name)
    return metrics


def verify_interval_coverage(metrics):
    columns = ["profile", "zi_target", "replication", "level", "class_index", "effect",
               "true", "lower_95_hdi", "upper_95_hdi", "truth_in_95_hdi"]
    frame = pd.read_csv(SIMULATION / "class_effects.csv.gz", usecols=columns)
    assert frame.level.eq("class").all()
    intervals = frame[frame.effect.isin(["NDE0", "NIE1"])].copy()
    assert len(intervals) == 120000
    keys = ["profile", "zi_target", "replication", "class_index", "effect"]
    assert not intervals.duplicated(keys).any()
    for col in ("true", "lower_95_hdi", "upper_95_hdi"):
        intervals[col] *= 100
    intervals["target_percent"] = intervals.zi_target.mul(100).round().astype(int)
    counts = []
    for i, profile in enumerate(PROFILES):
        for j, effect in enumerate(("NDE0", "NIE1")):
            number = 7 + 2*i + j
            for target in TARGETS:
                group = intervals[(intervals.profile == profile) & (intervals.effect == effect)
                                  & (intervals.target_percent == target)]
                assert len(group) == 2000 and group.groupby("replication").size().eq(20).all()
                lo = group.lower_95_hdi.to_numpy()
                hi = group.upper_95_hdi.to_numpy()
                truth = group.true.to_numpy()
                covered = (lo <= truth) & (truth <= hi)
                np.testing.assert_array_equal(covered, group.truth_in_95_hdi.to_numpy())
                ref = metrics[(metrics.profile == profile) & (metrics.effect == effect)
                              & (metrics.target_percent == target)]
                assert len(ref) == 1 and abs(covered.mean() - ref.coverage.iloc[0]) < 1e-12
                counts.append((number, profile, effect, target, int(covered.sum()), len(group)))
    pd.DataFrame(counts, columns=["figure", "profile", "effect", "target", "covered", "total"]).to_csv(
        TABLES / "interval_plot_coverage.csv", index=False)


def simulation_sensitivity():
    """Render Figure S17 from the simulation quadrature summaries."""
    data = pd.read_csv(SIMULATION / "rho_conditions.csv")
    data = data[data.effect.eq("NIE1")].copy()
    assert len(data) == 570 and data.n_datasets.eq(100).all()
    data["target_percent"] = data.zi_target.mul(100).round().astype(int)
    limits = (-58.43878984786517, 45.089843151247855)
    handles = [line_handle(f"{target}%", color, linestyle=ls)
               for target, color, ls in zip(TARGETS, TARGET_COLORS, TARGET_STYLES)]
    for profile, (label, _, _) in PROFILES.items():
        fig, ax = panel(left=.17, bottom=.22)
        hline(ax)
        ax.axvline(0, lw=.85, color=GRAY, ls=":", zorder=1)
        for target, color, ls in zip(TARGETS, TARGET_COLORS, TARGET_STYLES):
            rows = data[data.profile.eq(profile) & data.target_percent.eq(target)].sort_values("rho")
            assert len(rows) == 19
            x = rows.rho.to_numpy()
            ax.fill_between(x, 100*rows.q10_estimate.to_numpy(), 100*rows.q90_estimate.to_numpy(),
                            color=color, alpha=.105, linewidth=0, zorder=2)
            ax.plot(x, 100*rows.mean_estimate, color=color, ls=ls, lw=1.32, zorder=3)
        ax.set(xlim=(-.94,.94), ylim=limits, xticks=[-.9,-.6,-.3,0,.3,.6,.9],
               xlabel=RHO_LABEL, ylabel="Equal-class NIE(1) (pp)")
        ax.yaxis.set_major_locator(MaxNLocator(6))
        panel_legend(ax, handles, cols=3, title="Target mean additional-zero probability")
        write_panel(fig, "supplementary", 17, label.lower())


def make_tables(section):
    TABLES.mkdir(exist_ok=True, parents=True)
    if section == "recens":
        pd.read_csv(RECENS / "class_summary.csv").to_csv(TABLES / "table_s1_sample.csv", index=False)
        data = pd.read_csv(RECENS / "primary" / "effects.csv")
        data.loc[data.group.eq("Upper") & data.quantity.isin(
            ["r00", "r10", "r01", "r11", *EFFECTS]
        )].to_csv(TABLES / "table_1_upper_risks_effects.csv", index=False)
        for variant, number in (("primary", 2), ("swapped", 3)):
            rows = pd.read_csv(RECENS / variant / "figure_stats.csv")
            rows = rows.loc[rows.group.ne("Equal-class")]
            rows.to_csv(TABLES / f"table_s{number}_{variant}.csv", index=False)
    else:
        design = pd.read_csv(Path("config", "simulation_design.csv"))
        profiles = pd.read_csv(Path("config", "simulation_profiles.csv"))
        counts = design.groupby(["profile", "zi_percent"]).size()
        assert counts.nunique() == 1
        targets = ", ".join(f"{target}%" for target in sorted(design.zi_percent.unique()))
        factors = [
            ("Number of classrooms", "20"),
            ("Classroom size", "20, 25, or 30"),
            ("Latent dimension", "2"),
            ("Exposure probability", "0.15"),
        ]
        for profile in profiles.itertuples():
            proportions = ", ".join(f"{100*v:g}%" for v in
                                    (profile.lost, profile.none, profile.new, profile.kept))
            setting = profile.thresholds if profile.profile == "balanced" else proportions
            factors.append((profile.label, setting))
        factors.extend([
            ("Mean additional-zero targets", targets),
            ("Replications per condition", str(counts.iloc[0])),
        ])
        pd.DataFrame(factors, columns=["factor", "setting"]).to_csv(
            TABLES / "table_2_simulation_design.csv", index=False
        )
        metrics = pd.read_csv(SIMULATION / "metrics.csv")
        for effect, number in (("NDE0", 4), ("NIE1", 5)):
            rows = metrics.loc[metrics.effect.eq(effect)].copy()
            for col in ("mean_bias", "rmse", "mean_interval_width", "coverage",
                        "coverage_lower", "coverage_upper"):
                rows[col] *= 100
            rows.to_csv(TABLES / f"table_s{number}_{effect.lower()}.csv", index=False)


def main():
    parser = argparse.ArgumentParser(description="Plot the main statistical results and export result tables.")
    parser.add_argument("section", nargs="?", default="all",
                        choices=("all", "recens", "simulation", "s17"))
    section = parser.parse_args().section
    if section == "s17":
        simulation_sensitivity()
        print(OUTPUT / "supplementary" / "figS17", flush=True)
        return

    if section in ("all", "recens"):
        make_tables("recens")
        observed_and_support()
        empirical_panels()
        ppc_panels()
        rho_panels()
    if section in ("all", "simulation"):
        make_tables("simulation")
        metrics = simulations()
        simulation_sensitivity()
        verify_interval_coverage(metrics)
    print(f"Figure output: {OUTPUT}. Table output: {TABLES}.", flush=True)


if __name__ == "__main__":
    main()
