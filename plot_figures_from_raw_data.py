"""Create publication figures from organized_raw_measurements.xlsx."""

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D


SCRIPT_DIR = Path(__file__).resolve().parent
INPUT = SCRIPT_DIR / "organized_raw_measurements.xlsx"
OUTPUT_DIR = SCRIPT_DIR / "figures_from_organized_raw"
TREATMENT_ORDER = ("C1", "C2", "C3", "T1", "T2", "T3", "T4", "T5", "T6", "T7")
CONTROLS = TREATMENT_ORDER[:3]
TREATMENTS = TREATMENT_ORDER[3:]

mpl.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Palatino Linotype", "Book Antiqua", "Palatino", "DejaVu Serif"],
    "font.size": 11,
    "axes.titlesize": 12,
    "axes.labelsize": 11,
    "xtick.labelsize": 10,
    "ytick.labelsize": 10,
    "legend.fontsize": 10,
    "figure.titlesize": 13,
    "axes.linewidth": 0.8,
})


def save_figure(fig, name):
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    png = OUTPUT_DIR / f"{name}.png"
    fig.savefig(png, dpi=600, bbox_inches="tight", facecolor="white")
    fig.savefig(png.with_suffix(".pdf"), bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved {png.name} and {png.with_suffix('.pdf').name}")


def read_sheet(name):
    return pd.read_excel(INPUT, sheet_name=name)


def means_by_condition(sheet):
    frame = read_sheet(sheet)
    frame["Value"] = pd.to_numeric(frame["Value"], errors="coerce")
    return (
        frame.groupby(["Treatment", "Chamber", "Stage"], as_index=False)["Value"]
        .mean()
    )


def metadata():
    return read_sheet("Treatment_metadata").set_index("Treatment")


def parameter_summary():
    frames = {}
    for parameter in ("pH", "ORP", "SC", "DO"):
        frame = means_by_condition(parameter)
        if parameter == "SC":
            frame["Value"] = frame["Value"] / 1000.0
        frames[parameter] = frame
    return frames


def single_parameter_summary(sheet, filters=None):
    frame = read_sheet(sheet)
    frame["Value"] = pd.to_numeric(frame["Value"], errors="coerce")
    if filters:
        for column, value in filters.items():
            frame = frame[frame[column] == value]
    return frame.groupby("Treatment", as_index=False)["Value"].mean()


def physiology_summary():
    leaf = read_sheet("Leaf_length")
    leaf["Value"] = pd.to_numeric(leaf["Value"], errors="coerce")
    leaf = (
        leaf[(leaf["Day"] == 21) & (leaf["Replicate"] <= 3)]
        .groupby("Treatment", as_index=False)["Value"]
        .mean()
        .rename(columns={"Value": "Leaf_length"})
    )
    root = (
        single_parameter_summary("Root_length")
        .rename(columns={"Value": "Root_length"})
    )
    fresh = (
        single_parameter_summary("Final_fresh_mass")
        .rename(columns={"Value": "Fresh_mass"})
    )
    dry = (
        single_parameter_summary("Dry_mass")
        .rename(columns={"Value": "Dry_mass"})
    )
    return leaf.merge(root).merge(fresh).merge(dry)


def combined_summary():
    summaries = parameter_summary()
    records = []
    for treatment in TREATMENT_ORDER:
        row = {"Treatment": treatment}
        for parameter, frame in summaries.items():
            selected = frame[frame["Treatment"] == treatment]
            for entry in selected.itertuples():
                row[f"{parameter}_{entry.Chamber}_{entry.Stage}"] = entry.Value
        records.append(row)
    return pd.DataFrame(records)


def control_markers():
    return {"C1": "D", "C2": "^", "C3": "v"}


def treatment_markers():
    return {
        "T1": "o",
        "T2": "s",
        "T3": "^",
        "T4": "D",
        "T5": "v",
        "T6": "P",
        "T7": "X",
    }


def scatter_style():
    return {
        "C1": ("#D62728", "o"),
        "C2": ("#E69F00", "o"),
        "C3": ("#8E44AD", "o"),
        **dict(zip(
            TREATMENTS,
            zip(mpl.colormaps["viridis_r"](np.linspace(0, 1, 7)), (
                "o", "s", "^", "D", "v", "P", "X"
            )),
        )),
    }


def r_squared(x_values, y_values):
    slope, intercept = np.polyfit(x_values, y_values, 1)
    fitted = slope * x_values + intercept
    residual = np.sum((y_values - fitted) ** 2)
    total = np.sum((y_values - np.mean(y_values)) ** 2)
    return slope, intercept, 1 - residual / total


def plot_physchem_controls_treatments():
    data = combined_summary()
    dose = metadata()
    data["FL"] = data["Treatment"].map(dose["Cathode_FL_pct"])
    treatments = data[data["Treatment"].isin(TREATMENTS)]
    controls = data[data["Treatment"].isin(CONTROLS)]
    colors = dict(zip(
        sorted(treatments["FL"].unique()),
        mpl.colormaps["tab20"](np.linspace(0, 1, len(treatments["FL"].unique()))),
    ))
    metrics = (
        ("pH", "pH"),
        ("ORP", "ORP (mV)"),
        ("SC", "Specific conductance (mS cm$^{-1}$)"),
        ("DO", "Dissolved oxygen (mg L$^{-1}$)"),
    )
    fig, axes = plt.subplots(2, 4, figsize=(14.17, 7.5), dpi=600)
    for row, stage in enumerate(("Initial", "Final")):
        for column, (parameter, label) in enumerate(metrics):
            ax = axes[row, column]
            labels = []
            for chamber, marker, line_style in (
                ("Cathode", "s", "--"),
                ("Anode", "o", "-"),
            ):
                field = f"{parameter}_{chamber}_{stage}"
                x = treatments["FL"].to_numpy(dtype=float)
                y = treatments[field].to_numpy(dtype=float)
                edge = [colors[value] for value in x]
                ax.scatter(
                    x,
                    y,
                    s=75,
                    marker=marker,
                    facecolors="none" if chamber == "Cathode" else edge,
                    edgecolors=edge,
                    linewidths=1.8 if chamber == "Cathode" else 0.4,
                    alpha=0.55,
                )
                slope, intercept, score = r_squared(x, y)
                ax.plot(
                    np.linspace(x.min(), x.max(), 100),
                    slope * np.linspace(x.min(), x.max(), 100) + intercept,
                    linestyle=line_style,
                    color="#F58518" if chamber == "Cathode" else "#4C78A8",
                    linewidth=1.2,
                )
                labels.append(f"{chamber}: R$^2$={score:.3f}")

            for control, marker in control_markers().items():
                selected = controls[controls["Treatment"] == control]
                x = float(selected["FL"].iloc[0])
                for chamber in ("Cathode", "Anode"):
                    color = {"C1": "#D62728", "C2": "#9467BD", "C3": "#2CA02C"}[control]
                    ax.scatter(
                        x,
                        selected[f"{parameter}_{chamber}_{stage}"],
                        s=95,
                        marker=marker,
                        facecolors="none" if chamber == "Cathode" else color,
                        edgecolors=color,
                        linewidths=1.5,
                        alpha=0.55,
                        zorder=4,
                    )
            ax.set_title(
                f"{chr(97 + row * 4 + column)})",
                loc="left",
                fontweight="bold",
            )
            ax.text(
                1,
                1.02,
                "  |  ".join(labels),
                transform=ax.transAxes,
                ha="right",
                va="bottom",
                fontsize=10,
            )
            ax.set_xlabel("FL in cathode (%)")
            ax.set_ylabel(label)
            ax.set_xlim(left=0)
            ax.set_xticks(range(7))
            ax.grid(linestyle="--", linewidth=0.5, alpha=0.25)
            ax.spines[["top", "right"]].set_visible(False)

    fig.text(0.015, 0.73, "Initial conditions", rotation=90, va="center", fontsize=14)
    fig.text(0.015, 0.31, "Final conditions", rotation=90, va="center", fontsize=14)
    handles = [
        Line2D([0], [0], linestyle="none", marker="s", markerfacecolor="none", markeredgecolor="0.25", markersize=7, markeredgewidth=1.8),
        Line2D([0], [0], linestyle="none", marker="o", markerfacecolor="0.35", markeredgecolor="0.25", markersize=7),
    ]
    handles.extend(
        Line2D(
            [0],
            [0],
            linestyle="none",
            marker=control_markers()[control],
            markerfacecolor={"C1": "#D62728", "C2": "#9467BD", "C3": "#2CA02C"}[control],
            markeredgecolor={"C1": "#D62728", "C2": "#9467BD", "C3": "#2CA02C"}[control],
            markersize=7,
        )
        for control in CONTROLS
    )
    fig.subplots_adjust(left=0.07, right=0.995, bottom=0.16, top=0.96, wspace=0.34, hspace=0.46)
    fig.legend(
        handles,
        ["Cathode", "Anode", *CONTROLS],
        loc="lower center",
        bbox_to_anchor=(0.5, 0.015),
        ncol=5,
        frameon=False,
        fontsize=13,
    )
    save_figure(fig, "Fig2_physchem_controls_treatments_initial_final")


def delta_physiology_data():
    data = combined_summary().merge(physiology_summary(), on="Treatment")
    for parameter in ("pH", "ORP", "SC", "DO"):
        data[f"delta_{parameter}"] = (
            data[f"{parameter}_Anode_Initial"] - data[f"{parameter}_Anode_Final"]
        )
    return data


def plot_delta_points(ax, data, x_column, y_column):
    styles = scatter_style()
    for treatment in TREATMENT_ORDER:
        row = data[data["Treatment"] == treatment]
        color, marker = styles[treatment]
        ax.scatter(
            row[x_column],
            row[y_column],
            s=85,
            marker=marker,
            color=color,
            edgecolors="none",
            alpha=0.85,
            label=treatment,
            zorder=3,
        )


def plot_delta_eight_panel():
    data = delta_physiology_data()
    specs = (
        ("a)", "Leaf_length", "Leaf length (cm)", "delta_pH", "ΔpH (Initial − Final)"),
        ("b)", "Fresh_mass", "Fresh mass (g)", "delta_ORP", "ΔORP (Initial − Final, mV)"),
        ("c)", "Leaf_length", "Leaf length (cm)", "delta_SC", "ΔSpecific conductance\n(Initial − Final, mS cm$^{-1}$)"),
        ("d)", "Fresh_mass", "Fresh mass (g)", "delta_DO", "ΔDissolved oxygen\n(Initial − Final, mg L$^{-1}$)"),
        ("e)", "Root_length", "Root length (cm)", "delta_pH", "ΔpH (Initial − Final)"),
        ("f)", "Dry_mass", "Dry mass (g)", "delta_ORP", "ΔORP (Initial − Final, mV)"),
        ("g)", "Root_length", "Root length (cm)", "delta_SC", "ΔSpecific conductance\n(Initial − Final, mS cm$^{-1}$)"),
        ("h)", "Dry_mass", "Dry mass (g)", "delta_DO", "ΔDissolved oxygen\n(Initial − Final, mg L$^{-1}$)"),
    )
    fig, axes = plt.subplots(2, 4, figsize=(14.0, 7.0), dpi=600, layout="constrained")
    for ax, (panel, x_column, x_label, y_column, y_label) in zip(axes.ravel(), specs):
        ax.set_title(panel, loc="left", fontweight="bold", fontsize=15)
        ax.set_xlabel(x_label, fontsize=13)
        ax.set_ylabel(y_label, fontsize=12)
        ax.grid(linestyle="--", linewidth=0.5, alpha=0.25)
        ax.spines[["top", "right"]].set_visible(False)
        plot_delta_points(ax, data, x_column, y_column)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc="outside lower center",
        ncol=10,
        frameon=False,
        fontsize=12,
        handletextpad=0.4,
        columnspacing=1.0,
    )
    save_figure(fig, "Fig3_delta_anode_physiology_8panel")


def load_nutrients():
    nutrients = read_sheet("Plant_nutrients")
    for column in nutrients.columns[2:]:
        nutrients[column] = pd.to_numeric(nutrients[column], errors="coerce")
    return nutrients


def plot_plant_nutrients():
    metadata_frame = metadata()
    nutrients = load_nutrients()
    treatments = nutrients[nutrients["Treatment"].isin(TREATMENTS)].merge(
        metadata_frame[["Cathode_FL_pct"]],
        left_on="Treatment",
        right_index=True,
    )
    metrics = (
        ("K_mgL", "K", "#0072B2"),
        ("Mg_mgL", "Mg", "#009E73"),
        ("S_mgL", "S", "#D55E00"),
        ("Fe_mgL", "Fe", "#8E44AD"),
        ("Mn_mgL", "Mn", "#CC79A7"),
        ("Cu_mgL", "Cu", "#E69F00"),
    )
    fig, axes = plt.subplots(2, 3, figsize=(10.5, 7.0), dpi=600)
    for index, (ax, (column, symbol, color)) in enumerate(zip(axes.ravel(), metrics)):
        final = treatments[treatments["Stage"] == "Final"]
        initial = treatments[treatments["Stage"] == "Initial"]
        x = final["Cathode_FL_pct"].to_numpy(dtype=float)
        y = final[column].to_numpy(dtype=float)
        ax.scatter(
            x,
            y,
            marker="o",
            s=42,
            facecolor=color,
            edgecolor=color,
            linewidth=1.5,
            zorder=3,
            label="Final",
        )
        ax.scatter(
            initial["Cathode_FL_pct"],
            initial[column].fillna(0),
            marker="o",
            s=42,
            facecolor="none",
            edgecolor="#333333",
            linewidth=1.5,
            zorder=3,
            label="Initial",
        )
        _, _, score = r_squared(x, y)
        slope, intercept, _ = r_squared(x, y)
        trend_x = np.linspace(x.min(), x.max(), 100)
        ax.plot(trend_x, slope * trend_x + intercept, color=color, linewidth=1.6, linestyle="--")
        ax.set_title(f"{chr(97 + index)})", loc="left", fontweight="bold")
        ax.set_xlabel("FL in cathode (%)")
        ax.set_ylabel(f"{symbol} concentration (mg L$^{{-1}}$)")
        ax.set_xticks(range(7))
        ax.set_xlim(0, 6.4)
        ax.margins(y=0.18)
        ax.text(0.96, 0.94, f"Final $R^2$ = {score:.3f}", transform=ax.transAxes, ha="right", va="top", fontsize=11)
        ax.grid(axis="y", linestyle="--", linewidth=0.5, alpha=0.3)
        ax.spines[["top", "right"]].set_visible(False)
    handles = [
        Line2D([0], [0], linestyle="none", marker="o", markerfacecolor="black", markeredgecolor="black", markersize=6, markeredgewidth=1.5),
        Line2D([0], [0], linestyle="none", marker="o", markerfacecolor="none", markeredgecolor="black", markersize=6, markeredgewidth=1.5),
    ]
    fig.subplots_adjust(left=0.08, right=0.99, bottom=0.18, top=0.96, wspace=0.25, hspace=0.35)
    fig.legend(handles, ["Final", "Initial"], loc="lower center", bbox_to_anchor=(0.5, 0.055), ncol=2, frameon=False)
    fig.text(
        0.5,
        0.012,
        "Initial values below the detection limit (S and Mn) are plotted at zero.",
        ha="center",
        va="top",
        fontsize=11,
    )
    save_figure(fig, "Fig4_plant_nutrients_vs_cathode_FL_pct")


def plot_delta_matrix():
    data = delta_physiology_data()
    data["Leaf_root_ratio"] = data["Leaf_length"] / data["Root_length"]
    data["Fresh_dry_ratio"] = data["Fresh_mass"] / data["Dry_mass"]
    specs = (
        ("a)", "Leaf_root_ratio", "Leaf length / Root length", "delta_pH", "ΔpH (Initial − Final)"),
        ("b)", "Fresh_dry_ratio", "Fresh mass / Dry mass", "delta_ORP", "ΔORP (Initial − Final, mV)"),
        ("c)", "Leaf_root_ratio", "Leaf length / Root length", "delta_SC", "ΔSpecific conductance\n(Initial − Final, mS cm$^{-1}$)"),
        ("d)", "Fresh_dry_ratio", "Fresh mass / Dry mass", "delta_DO", "ΔDissolved oxygen\n(Initial − Final, mg L$^{-1}$)"),
    )
    fig, axes = plt.subplots(2, 2, figsize=(7.087, 7.087), dpi=600, layout="constrained")
    for ax, (panel, x_column, x_label, y_column, y_label) in zip(axes.ravel(), specs):
        ax.set_title(panel, loc="left", fontweight="bold")
        ax.set_xlabel(x_label)
        ax.set_ylabel(y_label)
        ax.grid(linestyle="--", linewidth=0.5, alpha=0.25)
        ax.spines[["top", "right"]].set_visible(False)
        plot_delta_points(ax, data, x_column, y_column)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncol=10, frameon=False, fontsize=9)
    save_figure(fig, "Fig5_delta_anode_physiology_2x2_matrix")


IDEAL_RANGES = {
    "P_mgL": (30.0, 50.0),
    "K_mgL": (150.0, 220.0),
    "Ca_mgL": (80.0, 120.0),
    "Mg_mgL": (30.0, 50.0),
    "S_mgL": (40.0, 60.0),
    "Fe_mgL": (2.0, 3.0),
    "Mn_mgL": (0.5, 0.7),
    "Cu_mgL": (0.0, 0.05),
    "Zn_mgL": (0.1, 0.2),
    "Mo_mgL": (0.0, 0.05),
}


def plot_nutrient_imbalance():
    nutrients = load_nutrients()
    final = nutrients[
        (nutrients["Stage"] == "Final") & nutrients["Treatment"].isin(TREATMENTS)
    ].copy()
    deviations = []
    for column, (lower, upper) in IDEAL_RANGES.items():
        values = final[column].to_numpy(dtype=float)
        deviations.append(np.where(
            values < lower,
            (lower - values) / (upper - lower),
            np.where(values > upper, (values - upper) / (upper - lower), 0.0),
        ))
    final["Imbalance"] = np.mean(deviations, axis=0)
    biomass = (
        single_parameter_summary("Dry_mass")
        .rename(columns={"Value": "Dry_mass"})
    )
    data = final.merge(biomass, on="Treatment")
    x = data["Imbalance"].to_numpy(dtype=float)
    y = data["Dry_mass"].to_numpy(dtype=float)
    slope, intercept, score = r_squared(x, y)
    fig, ax = plt.subplots(figsize=(6.0, 4.8), dpi=600)
    colors = mpl.colormaps["viridis"](np.linspace(0, 1, len(TREATMENTS)))
    for (row, color) in zip(data.itertuples(), colors):
        ax.scatter(
            row.Imbalance,
            row.Dry_mass,
            s=65,
            marker=treatment_markers()[row.Treatment],
            facecolors="white",
            edgecolors=color,
            linewidths=1.6,
            label=row.Treatment,
            zorder=3,
        )
    trend_x = np.linspace(x.min(), x.max(), 100)
    ax.plot(trend_x, slope * trend_x + intercept, color="#0072B2", linewidth=1.6, linestyle="--")
    ax.set_xlabel("Nutrient imbalance index")
    ax.set_ylabel("Dry biomass (g)")
    ax.text(0.96, 0.94, f"$R^2$ = {score:.3f}", transform=ax.transAxes, ha="right", va="top")
    ax.grid(axis="y", linestyle="--", linewidth=0.5, alpha=0.3)
    ax.spines[["top", "right"]].set_visible(False)
    ax.margins(x=0.08, y=0.18)
    ax.legend(loc="center left", bbox_to_anchor=(0.68, 0.5), frameon=False, fontsize=9)
    fig.subplots_adjust(bottom=0.24, left=0.16, right=0.97, top=0.94)
    fig.text(
        0.5,
        0.07,
        "Mean range-normalized deviation from ideal Allium concentrations;\n"
        "values below detection were treated as zero. Treatments T1-T7.",
        ha="center",
        va="center",
        fontsize=8.5,
        color="#555555",
    )
    save_figure(fig, "Fig6_nutrient_imbalance_vs_dry_biomass")


def main():
    required = {
        "pH", "ORP", "SC", "DO", "Leaf_length", "Root_length",
        "Final_fresh_mass", "Dry_mass", "Treatment_metadata",
        "Plant_nutrients",
    }
    available = set(pd.ExcelFile(INPUT).sheet_names)
    missing = required - available
    if missing:
        raise ValueError(f"Missing required sheets in {INPUT.name}: {sorted(missing)}")
    plot_physchem_controls_treatments()
    plot_delta_eight_panel()
    plot_plant_nutrients()
    plot_delta_matrix()
    plot_nutrient_imbalance()


if __name__ == "__main__":
    main()
