import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

# ============================================================
# 1. FILE LOCATION
# ============================================================

file_path = Path("/Users/victoriatreder/Downloads/Experimento 4 Victoria Replicas.xlsx")

# Folder where graphs will be saved
output_folder = Path("line_graphs")
output_folder.mkdir(exist_ok=True)


# ============================================================
# 2. GENERAL GRAPH SETTINGS
# ============================================================

# Treatment order
treatment_order = [
    "C1", "C2", "C3",
    "T1", "T2", "T3", "T4", "T5", "T6", "T7"]

# Consistent colors for treatments
# You can change these if desired
treatment_colors = {
    "C1": "#00539B",
    "C2": "#18A9E0",
    "C3": "#001F6B",
    "T1": "#C8C8C8",
    "T2": "#00B24C",
    "T3": "#8BC34A",
    "T4": "#F9C000",
    "T5": "#E97931",
    "T6": "#D43F2F",
    "T7": "#8E44AD"}


def format_graph(ax, title, xlabel, ylabel):
    """
    Apply consistent publication-style formatting.
    """

    ax.set_title(title, fontsize=15, fontweight="bold")
    ax.set_xlabel(xlabel, fontsize=12)
    ax.set_ylabel(ylabel, fontsize=12)

    ax.tick_params(axis="both", labelsize=10)

    ax.grid(
        axis="y",
        linestyle="--",
        linewidth=0.7,
        alpha=0.4)

    # Remove top and right borders
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.legend(
        title="Treatment",
        bbox_to_anchor=(1.02, 1),
        loc="upper left",
        frameon=False)

    plt.tight_layout()


# ============================================================
# 3. pH
# ============================================================

df = pd.read_excel(file_path, sheet_name="pH", header=None)

# Treatment column
treatments = df.iloc[5:, 2].astype(str)

# Initial/final values
initial_anode = pd.to_numeric(df.iloc[5:, 4], errors="coerce")
initial_cathode = pd.to_numeric(df.iloc[5:, 7], errors="coerce")

final_anode = pd.to_numeric(df.iloc[5:, 10], errors="coerce")
final_cathode = pd.to_numeric(df.iloc[5:, 13], errors="coerce")

ph_data = pd.DataFrame({
    "Treatment": treatments,
    "Initial Anode": initial_anode,
    "Initial Cathode": initial_cathode,
    "Final Anode": final_anode,
    "Final Cathode": final_cathode})

ph_summary = ph_data.groupby("Treatment", sort=False).first()

fig, ax = plt.subplots(figsize=(9, 6))

x = np.arange(2)

for treatment in treatment_order:

    if treatment not in ph_summary.index:
        continue

    values = [
        ph_summary.loc[treatment, "Initial Anode"],
        ph_summary.loc[treatment, "Final Anode"]]

    if not np.all(pd.isna(values)):
        ax.plot(
            x,
            values,
            marker="o",
            linewidth=2,
            markersize=6,
            label=treatment,
            color=treatment_colors[treatment])

ax.set_xticks(x)
ax.set_xticklabels(["Initial", "Final"])

format_graph(
    ax,
    "pH — Anode",
    "Sampling time",
    "pH")

plt.savefig(
    output_folder / "pH_Anode.png",
    dpi=600,
    bbox_inches="tight")
plt.show()


# ============================================================
# 4. CE / ELECTRICAL CONDUCTIVITY
# ============================================================

df = pd.read_excel(file_path, sheet_name="CE", header=None)

treatments = df.iloc[5:, 2].astype(str)

initial_anode = pd.to_numeric(df.iloc[5:, 4], errors="coerce")
initial_cathode = pd.to_numeric(df.iloc[5:, 7], errors="coerce")

final_anode = pd.to_numeric(df.iloc[5:, 10], errors="coerce")
final_cathode = pd.to_numeric(df.iloc[5:, 13], errors="coerce")

ce_data = pd.DataFrame({
    "Treatment": treatments,
    "Initial Anode": initial_anode,
    "Initial Cathode": initial_cathode,
    "Final Anode": final_anode,
    "Final Cathode": final_cathode})

ce_summary = ce_data.groupby("Treatment", sort=False).first()

fig, ax = plt.subplots(figsize=(9, 6))

x = np.arange(2)

for treatment in treatment_order:

    if treatment not in ce_summary.index:
        continue

    values = [
        ce_summary.loc[treatment, "Initial Anode"],
        ce_summary.loc[treatment, "Final Anode"]]

    if not np.all(pd.isna(values)):
        ax.plot(
            x,
            values,
            marker="o",
            linewidth=2,
            markersize=6,
            label=treatment,
            color=treatment_colors[treatment])

ax.set_xticks(x)
ax.set_xticklabels(["Initial", "Final"])

format_graph(
    ax,
    "Electrical Conductivity — Anode",
    "Sampling time",
    "Electrical conductivity (mS/cm)")

plt.savefig(
    output_folder / "CE_Anode.png",
    dpi=600,
    bbox_inches="tight")
plt.show()


# ============================================================
# 5. ORP
# ============================================================

df = pd.read_excel(file_path, sheet_name="ORP", header=None)

treatments = df.iloc[5:, 2].astype(str)

initial_anode = pd.to_numeric(df.iloc[5:, 4], errors="coerce")
initial_cathode = pd.to_numeric(df.iloc[5:, 7], errors="coerce")

final_anode = pd.to_numeric(df.iloc[5:, 10], errors="coerce")
final_cathode = pd.to_numeric(df.iloc[5:, 13], errors="coerce")

orp_data = pd.DataFrame({
    "Treatment": treatments,
    "Initial Anode": initial_anode,
    "Initial Cathode": initial_cathode,
    "Final Anode": final_anode,
    "Final Cathode": final_cathode})

orp_summary = orp_data.groupby("Treatment", sort=False).first()

fig, ax = plt.subplots(figsize=(9, 6))

x = np.arange(2)

for treatment in treatment_order:

    if treatment not in orp_summary.index:
        continue

    values = [
        orp_summary.loc[treatment, "Initial Anode"],
        orp_summary.loc[treatment, "Final Anode"]]

    if not np.all(pd.isna(values)):
        ax.plot(
            x,
            values,
            marker="o",
            linewidth=2,
            markersize=6,
            label=treatment,
            color=treatment_colors[treatment])

ax.set_xticks(x)
ax.set_xticklabels(["Initial", "Final"])

format_graph(
    ax,
    "Oxidation-Reduction Potential — Anode",
    "Sampling time",
    "ORP (mV)")

plt.savefig(
    output_folder / "ORP_Anode.png",
    dpi=600,
    bbox_inches="tight")
plt.show()


# ============================================================
# 6. DISSOLVED OXYGEN
# ============================================================

df = pd.read_excel(file_path, sheet_name="OD", header=None)

treatments = df.iloc[5:, 2].astype(str)

# Based on the worksheet structure:
# Initial anode average = column 6
# Initial cathode average = column 11
# Final anode average = column 16
# Final cathode average = column 21

initial_anode = pd.to_numeric(df.iloc[5:, 6], errors="coerce")
initial_cathode = pd.to_numeric(df.iloc[5:, 11], errors="coerce")

final_anode = pd.to_numeric(df.iloc[5:, 16], errors="coerce")
final_cathode = pd.to_numeric(df.iloc[5:, 21], errors="coerce")

od_data = pd.DataFrame({
    "Treatment": treatments,
    "Initial Anode": initial_anode,
    "Initial Cathode": initial_cathode,
    "Final Anode": final_anode,
    "Final Cathode": final_cathode})

od_summary = od_data.groupby("Treatment", sort=False).first()

fig, ax = plt.subplots(figsize=(9, 6))

x = np.arange(2)

for treatment in treatment_order:

    if treatment not in od_summary.index:
        continue

    values = [
        od_summary.loc[treatment, "Initial Anode"],
        od_summary.loc[treatment, "Final Anode"]]

    if not np.all(pd.isna(values)):
        ax.plot(
            x,
            values,
            marker="o",
            linewidth=2,
            markersize=6,
            label=treatment,
            color=treatment_colors[treatment])

ax.set_xticks(x)
ax.set_xticklabels(["Initial", "Final"])

format_graph(
    ax,
    "Dissolved Oxygen — Anode",
    "Sampling time",
    "Dissolved oxygen (mg/L)")

plt.savefig(
    output_folder / "OD_Anode.png",
    dpi=600,
    bbox_inches="tight")
plt.show()


# ============================================================
# 7. TEMPERATURE
# ============================================================

df = pd.read_excel(file_path, sheet_name="T", header=None)

treatments = df.iloc[5:, 2].astype(str)

initial_anode = pd.to_numeric(df.iloc[5:, 5], errors="coerce")
initial_cathode = pd.to_numeric(df.iloc[5:, 9], errors="coerce")

final_anode = pd.to_numeric(df.iloc[5:, 13], errors="coerce")
final_cathode = pd.to_numeric(df.iloc[5:, 17], errors="coerce")

temp_data = pd.DataFrame({
    "Treatment": treatments,
    "Initial Anode": initial_anode,
    "Initial Cathode": initial_cathode,
    "Final Anode": final_anode,
    "Final Cathode": final_cathode})

temp_summary = temp_data.groupby("Treatment", sort=False).first()

fig, ax = plt.subplots(figsize=(9, 6))

x = np.arange(2)

for treatment in treatment_order:

    if treatment not in temp_summary.index:
        continue

    values = [
        temp_summary.loc[treatment, "Initial Anode"],
        temp_summary.loc[treatment, "Final Anode"]]

    if not np.all(pd.isna(values)):
        ax.plot(
            x,
            values,
            marker="o",
            linewidth=2,
            markersize=6,
            label=treatment,
            color=treatment_colors[treatment])

ax.set_xticks(x)
ax.set_xticklabels(["Initial", "Final"])

format_graph(
    ax,
    "Temperature — Anode",
    "Sampling time",
    "Temperature (°C)")

plt.savefig(
    output_folder / "Temperature_Anode.png",
    dpi=600,
    bbox_inches="tight")

plt.show()


# ============================================================
# 8. VOLTAGE
# ============================================================

df = pd.read_excel(file_path, sheet_name="Voltaje", header=None)

# Time points are contained in row 3
time_points = pd.to_numeric(df.iloc[3, 3:], errors="coerce")

# Treatment identifiers
treatments = df.iloc[4:, 2].astype(str)

voltage_data = df.iloc[4:, 3:].apply(
    pd.to_numeric,
    errors="coerce")

fig, ax = plt.subplots(figsize=(11, 7))

for i, treatment in enumerate(treatments):

    if treatment not in treatment_order:
        continue

    values = voltage_data.iloc[i].values

    valid = (
        ~pd.isna(time_points.values)
        & ~pd.isna(values))

    if valid.sum() == 0:
        continue

    ax.plot(
        time_points.values[valid],
        values[valid],
        marker="o",
        linewidth=1.8,
        markersize=4,
        label=treatment,
        color=treatment_colors[treatment])

format_graph(
    ax,
    "Voltage Over Time",
    "Time (days)",
    "Voltage (mV)")

plt.savefig(
    output_folder / "Voltage.png",
    dpi=600,
    bbox_inches="tight")

plt.show()


# ============================================================
# 9. LEAF DATA
# ============================================================

df = pd.read_excel(file_path, sheet_name="Leaf", header=None)

treatments = df.iloc[4:, 2].astype(str)

# Leaf length appears to have: measurements in columns 3–5 mean in column 5

leaf_length = pd.to_numeric(
    df.iloc[4:, 5],
    errors="coerce")

leaf_data = pd.DataFrame({
    "Treatment": treatments,
    "Leaf Length": leaf_length})

leaf_summary = (
    leaf_data
    .groupby("Treatment", sort=False)["Leaf Length"]
    .mean())

# Leaf measurements are final measurements rather than repeated time points, so plot them as a connected profile across treatment groups.

fig, ax = plt.subplots(figsize=(10, 6))

x = np.arange(len(treatment_order))

y = [
    leaf_summary.get(treatment, np.nan)
    for treatment in treatment_order]

ax.plot(
    x,
    y,
    marker="o",
    linewidth=2,
    markersize=6)

ax.set_xticks(x)
ax.set_xticklabels(treatment_order)

format_graph(
    ax,
    "Final Leaf Length",
    "Treatment",
    "Leaf length (cm)")

# Remove treatment legend because treatment is already represented on the x-axis.
ax.get_legend().remove()

plt.savefig(
    output_folder / "Leaf_Length.png",
    dpi=600,
    bbox_inches="tight")
plt.show()