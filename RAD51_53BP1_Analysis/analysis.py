import pandas as pd
import os
import matplotlib.pyplot as plt
import matplotlib
matplotlib.use("Agg")

# -------------------------------------------------------
# STEP 1: Set the folder path where CSV files are located
# -------------------------------------------------------
folder = r"."

# -------------------------------------------------------
# STEP 2: List of input CSV files
# -------------------------------------------------------
input_files = [
    "KO.Nuclei.csv",
    "KO.RAD51_Filtered.csv",
    "CTRL.Nuclei.csv",
    "CTRL.RAD51_Filtered.csv",
]

# -------------------------------------------------------
# STEP 3: Set the output Excel file name
# -------------------------------------------------------
output_file = os.path.join(folder, "comparison.xlsx")

# -------------------------------------------------------
# STEP 4: Pre-compute grand totals from Nuclei files
# -------------------------------------------------------
nuclei_files = {
    "KO.Nuclei":   "KO.Nuclei.csv",
    "CTRL.Nuclei": "CTRL.Nuclei.csv",
}

grand_totals = {}
nuclei_dfs = {}

for sheet_base, filename in nuclei_files.items():
    filepath = os.path.join(folder, filename)
    df = pd.read_csv(filepath)
    df["NucNumber"] = range(1, len(df) + 1)
    nuclei_dfs[sheet_base] = df
    label = "KO" if "KO" in sheet_base else "CTRL"
    grand_totals[label] = {
        "Sum_of_AreaShape_Area": df["AreaShape_Area"].sum(),
        "N_of_Nuclei": int(df["NucNumber"].max()),
        "Sum_of_Children_RAD51_Filtered_Count": df["Children_RAD51_Filtered_Count"].sum(),
    }

ctrl_avg_area = grand_totals["CTRL"]["Sum_of_AreaShape_Area"] / grand_totals["CTRL"]["N_of_Nuclei"]

# -------------------------------------------------------
# STEP 5: Write all sheets to Excel
# -------------------------------------------------------
with pd.ExcelWriter(output_file, engine="openpyxl") as writer:

    for filename in input_files:
        filepath = os.path.join(folder, filename)
        sheet_name = os.path.splitext(filename)[0]
        df = pd.read_csv(filepath)

        if "Nuclei" in sheet_name:
            df["NucNumber"] = range(1, len(df) + 1)

        if "RAD51" in sheet_name:
            df["FociNumber"] = range(1, len(df) + 1)

        df.to_excel(writer, sheet_name=sheet_name, index=False)
        print(f"Sheet '{sheet_name}' added ({len(df)} rows)")

    # -------------------------------------------------------
    # STEP 6: Create pivot sheets
    # -------------------------------------------------------
    pivot_data = {}

    for sheet_base, df in nuclei_dfs.items():

        pivot = df.groupby("NucNumber", as_index=False).agg(
            Sum_of_AreaShape_Area=("AreaShape_Area", "sum"),
            Sum_of_Children_RAD51_Filtered_Count=("Children_RAD51_Filtered_Count", "sum"),
        )

        pivot.rename(columns={"NucNumber": "Row Label"}, inplace=True)

        pivot["rad51 count/normalized nuclei"] = pivot["Sum_of_Children_RAD51_Filtered_Count"] / \
                                                 (pivot["Sum_of_AreaShape_Area"] / ctrl_avg_area)

        pivot_data[sheet_base] = pivot.copy()

        grand_total_row = pd.DataFrame([{
            "Row Label": "Grand Total",
            "Sum_of_AreaShape_Area": pivot["Sum_of_AreaShape_Area"].sum(),
            "Sum_of_Children_RAD51_Filtered_Count": pivot["Sum_of_Children_RAD51_Filtered_Count"].sum(),
            "rad51 count/normalized nuclei": "",
        }])
        pivot = pd.concat([pivot, grand_total_row], ignore_index=True)

        pivot_sheet_name = sheet_base + ".pivot"
        pivot.to_excel(writer, sheet_name=pivot_sheet_name, index=False)
        print(f"Sheet '{pivot_sheet_name}' added ({len(pivot)} rows)")

    # -------------------------------------------------------
    # STEP 7: Load RAD51 data for foci calculations
    # -------------------------------------------------------
    rad51_files = {
        "KO":   "KO.RAD51_Filtered.csv",
        "CTRL": "CTRL.RAD51_Filtered.csv",
    }

    rad51_data = {}
    for label, filename in rad51_files.items():
        filepath = os.path.join(folder, filename)
        df_rad = pd.read_csv(filepath)
        df_rad_all = df_rad.copy()
        df_rad_filtered = df_rad[df_rad["Parent_Nuclei"].notna() & (df_rad["Parent_Nuclei"] != 0)]
        rad51_data[label] = {"filtered": df_rad_filtered, "all": df_rad_all}

    # -------------------------------------------------------
    # STEP 8: Calculate comparison metrics
    # -------------------------------------------------------
    ko_area_per_nuc   = grand_totals["KO"]["Sum_of_AreaShape_Area"]   / grand_totals["KO"]["N_of_Nuclei"]
    ctrl_area_per_nuc = grand_totals["CTRL"]["Sum_of_AreaShape_Area"] / grand_totals["CTRL"]["N_of_Nuclei"]

    ko_ctrl_ratio_ko   = ko_area_per_nuc / ctrl_area_per_nuc
    ko_ctrl_ratio_ctrl = 1

    rad51_normalized_ko   = grand_totals["KO"]["Sum_of_Children_RAD51_Filtered_Count"]   / (ko_ctrl_ratio_ko   * grand_totals["KO"]["N_of_Nuclei"])
    rad51_normalized_ctrl = grand_totals["CTRL"]["Sum_of_Children_RAD51_Filtered_Count"] / (ko_ctrl_ratio_ctrl * grand_totals["CTRL"]["N_of_Nuclei"])

    fold_change_f = (grand_totals["KO"]["Sum_of_Children_RAD51_Filtered_Count"]   / grand_totals["KO"]["Sum_of_AreaShape_Area"]) / \
                    (grand_totals["CTRL"]["Sum_of_Children_RAD51_Filtered_Count"] / grand_totals["CTRL"]["Sum_of_AreaShape_Area"])

    mean_area_ko   = rad51_data["KO"]["filtered"]["AreaShape_Area"].mean()
    mean_area_ctrl = rad51_data["CTRL"]["filtered"]["AreaShape_Area"].mean()

    median_area_ko   = rad51_data["KO"]["filtered"]["AreaShape_Area"].median()
    median_area_ctrl = rad51_data["CTRL"]["filtered"]["AreaShape_Area"].median()

    pct_foci_gt25_ko   = len(rad51_data["KO"]["filtered"][rad51_data["KO"]["filtered"]["AreaShape_Area"] > 25])     / len(rad51_data["KO"]["filtered"])
    pct_foci_gt25_ctrl = len(rad51_data["CTRL"]["filtered"][rad51_data["CTRL"]["filtered"]["AreaShape_Area"] > 25]) / len(rad51_data["CTRL"]["filtered"])

    def cytosolic(df_all):
        count_0   = (df_all["Parent_Nuclei"] == 0).sum()
        count_gt0 = (df_all["Parent_Nuclei"] > 0).sum()
        return count_0 / (count_0 + count_gt0)

    cytosolic_ko   = cytosolic(rad51_data["KO"]["all"])
    cytosolic_ctrl = cytosolic(rad51_data["CTRL"]["all"])

    # -------------------------------------------------------
    # STEP 9: Create comparison sheet
    # -------------------------------------------------------
    comparison = pd.DataFrame({
        "cell Labels":                              ["KO", "CTRL"],
        "Sum of AreaShape_Area (Dapi+)":            [grand_totals["KO"]["Sum_of_AreaShape_Area"],   grand_totals["CTRL"]["Sum_of_AreaShape_Area"]],
        "N of Nuclei":                              [grand_totals["KO"]["N_of_Nuclei"],             grand_totals["CTRL"]["N_of_Nuclei"]],
        "Sum of Children_RAD51_Filtered_Count":     [grand_totals["KO"]["Sum_of_Children_RAD51_Filtered_Count"], grand_totals["CTRL"]["Sum_of_Children_RAD51_Filtered_Count"]],
        "RAD51 filtered count/dapi+ area":          [grand_totals["KO"]["Sum_of_Children_RAD51_Filtered_Count"] / grand_totals["KO"]["Sum_of_AreaShape_Area"],
                                                     grand_totals["CTRL"]["Sum_of_Children_RAD51_Filtered_Count"] / grand_totals["CTRL"]["Sum_of_AreaShape_Area"]],
        "FOLD CHANGE":                              [fold_change_f, ""],
        "RAD51 filtered count/normalized nuclei":   [rad51_normalized_ko, rad51_normalized_ctrl],
        "FOLD CHANGE.1":                            [rad51_normalized_ko / rad51_normalized_ctrl, ""],
        "KO/CTRL Nuclear area":                     [ko_ctrl_ratio_ko, ko_ctrl_ratio_ctrl],
        "mean area of nuc foci":                    [mean_area_ko, mean_area_ctrl],
        "median area of nuc foci":                  [median_area_ko, median_area_ctrl],
        "median area of nuc foci (%)":              [f"{median_area_ko / median_area_ctrl * 100:.1f}%", f"{median_area_ctrl / median_area_ctrl * 100:.1f}%"],
        "% of nuc foci>25":                         [f"{pct_foci_gt25_ko * 100:.1f}%", f"{pct_foci_gt25_ctrl * 100:.1f}%"],
        "cytosolic foci":                           [f"{cytosolic_ko * 100:.2f}%", f"{cytosolic_ctrl * 100:.2f}%"],
        "Average area of Nucleia":                  [ko_area_per_nuc, ctrl_area_per_nuc],
    })

    comparison.to_excel(writer, sheet_name="comparison", index=False)
    print(f"Sheet 'comparison' added")

    # -------------------------------------------------------
    # STEP 10: Create DATA for plot 1 sheet
    # -------------------------------------------------------
    plot1_frames = []
    group_names = {"KO.Nuclei": "4T1 KO Rad51", "CTRL.Nuclei": "4T1 CTRL Rad51"}

    for sheet_base in ["CTRL.Nuclei", "KO.Nuclei"]:
        pv = pivot_data[sheet_base]
        frame = pd.DataFrame({
            "DATE":                                      "",
            "Group":                                     group_names[sheet_base],
            "Replicate":                                 "",
            "variable 1: rad51 count/normalized nuclei": pv["rad51 count/normalized nuclei"].values,
        })
        plot1_frames.append(frame)

    plot1 = pd.concat(plot1_frames, ignore_index=True)
    plot1.to_excel(writer, sheet_name="DATA for plot 1", index=False)
    print(f"Sheet 'DATA for plot 1' added ({len(plot1)} rows)")

    # -------------------------------------------------------
    # STEP 11: Create DATA for plot 2 sheet
    # -------------------------------------------------------
    plot2_frames = []
    group_names_rad51 = {"KO": "4T1 KO Rad51", "CTRL": "4T1 CTRL Rad51"}

    for label in ["CTRL", "KO"]:
        data = rad51_data[label]
        df_filtered = data["filtered"].sort_values("Parent_Nuclei")
        frame = pd.DataFrame({
            "DATE":                                 "",
            "Group":                                group_names_rad51[label],
            "Replicate":                            "",
            "variable 2: Nuclear Foci Area(pixel)": df_filtered["AreaShape_Area"].values,
        })
        plot2_frames.append(frame)

    plot2 = pd.concat(plot2_frames, ignore_index=True)
    plot2.to_excel(writer, sheet_name="DATA for plot 2", index=False)
    print(f"Sheet 'DATA for plot 2' added ({len(plot2)} rows)")

print(f"\nOutput saved: {output_file}")

# -------------------------------------------------------
# STEP 12: Save charts as JPG files
# -------------------------------------------------------
colors = ["#2E86AB", "#E84855"]  # teal blue for KO, crimson for CTRL

charts = [
    {
        "title": "P53bp1 foci /normalized nuclei",
        "filename": "chart1_P53bp1_normalized.jpg",
        "values": [rad51_normalized_ko, rad51_normalized_ctrl],
        "ylabel": "",
        "pct": False,
    },
    {
        "title": "% of nuc foci>25",
        "filename": "chart2_pct_foci_gt25.jpg",
        "values": [pct_foci_gt25_ko * 100, pct_foci_gt25_ctrl * 100],
        "ylabel": "",
        "pct": True,
    },
    {
        "title": "median area of nuc foci",
        "filename": "chart3_median_area.jpg",
        "values": [median_area_ko / median_area_ctrl * 100, 100],
        "ylabel": "Area (μm²)",
        "pct": True,
    },
]

for chart in charts:
    fig, ax = plt.subplots(figsize=(3, 4))
    bars = ax.bar(["KO", "CTRL"], chart["values"], color=colors, width=0.5,
                  edgecolor="black", linewidth=0.8)
    ax.set_title(chart["title"], fontsize=11, fontweight="bold", pad=10)
    ax.set_ylabel(chart["ylabel"], fontsize=10)
    ax.tick_params(axis="both", labelsize=10)
    if chart["pct"]:
        ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda x, _: f"{x:.0f}%"))
    ax.set_ylim(bottom=0)
    ax.yaxis.grid(True, linestyle="--", linewidth=0.5, alpha=0.7)
    ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(0.8)
    ax.spines["bottom"].set_linewidth(0.8)
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")
    plt.tight_layout()
    filepath = os.path.join(folder, chart["filename"])
    plt.savefig(filepath, format="jpg", dpi=300, bbox_inches="tight")
    plt.close()
    print(f"Chart saved: {chart['filename']}")