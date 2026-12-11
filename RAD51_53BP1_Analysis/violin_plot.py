import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib
matplotlib.use("Agg")
from pathlib import Path
from collections import defaultdict

# -------------------------------------------------------
# STEP 1: Input / output paths
# -------------------------------------------------------
input_file    = Path(__file__).parent / "data.xlsx"
calc_file     = Path(__file__).parent / "data_normalized.xlsx"
output_folder = Path(__file__).parent / "violin_outputs_publication"
output_folder.mkdir(exist_ok=True)

# -------------------------------------------------------
# STEP 2: Plot styling
# -------------------------------------------------------
plt.rcParams.update({
    "font.family":     "Arial",
    "font.size":       10,
    "axes.labelsize":  11,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "axes.linewidth":  0.8,
})

def get_group_color(group_name):
    g = str(group_name).upper()
    if "CTRL" in g:
        return "#E84855"
    elif "KO" in g:
        return "#2E86AB"
    return "#B0B0B0"

def clean_label(col_name):
    s = col_name.strip()
    if re.match(r"(?i)^normalized", s):
        return s[0].upper() + s[1:]
    cleaned = re.sub(r"(?i)^variable\s*\d+\s*[:\-]\s*", "", s).strip()
    if cleaned:
        cleaned = cleaned[0].upper() + cleaned[1:]
    return cleaned

def norm_col_name(col_name):
    stripped = re.sub(r"(?i)^variable\s*\d+\s*[:\-]\s*", "", col_name).strip()
    return f"normalized {stripped}"

# -------------------------------------------------------
# FIX 1: Sort groups so CTRL is always left, KO always right
# -------------------------------------------------------
def sort_groups(groups):
    def priority(g):
        u = str(g).upper()
        if "CTRL" in u: return 0
        if "KO"   in u: return 1
        return 2
    return sorted(groups, key=priority)

# -------------------------------------------------------
# FIX 3: Correct group-label prefix using the sheet marker
# -------------------------------------------------------
def fix_group_labels(groups, marker):
    correct = marker.upper()
    result  = []
    for g in groups:
        fixed = re.sub(
            r"(?i)^[^_\-\s]+(?=[_\-\s]*(ctrl|ko))",
            correct,
            str(g)
        )
        result.append(fixed)
    return result

# -------------------------------------------------------
# STEP 3: Build data_normalized.xlsx
#
# For every matching sheet:
#   1. Find the variable column (first non-fixed column).
#   2. Calculate CTRL-group mean.
#   3. Add  'normalized …'  column  =  value / CTRL mean.
#   4. Collect per-group stats for the Stats Summary sheet.
# Then write all data sheets + a "Stats Summary" sheet.
# -------------------------------------------------------
SHEET_PATTERN = re.compile(r"^(.+)-R(\d+)-V(\d+)$", re.IGNORECASE)
FIXED_COLS    = {"date", "group", "replicate"}

print("Building data_normalized.xlsx …")
xls_src    = pd.ExcelFile(input_file)
stats_rows = []   # accumulate one row per (sheet, group)

with pd.ExcelWriter(calc_file, engine="openpyxl") as writer:

    for sheet_name in xls_src.sheet_names:
        df = pd.read_excel(input_file, sheet_name=sheet_name)

        if not SHEET_PATTERN.match(sheet_name):
            df.to_excel(writer, sheet_name=sheet_name, index=False)
            continue

        vcols = [c for c in df.columns if c.strip().lower() not in FIXED_COLS]
        if not vcols:
            df.to_excel(writer, sheet_name=sheet_name, index=False)
            continue

        var_col  = vcols[0]
        norm_col = norm_col_name(var_col)

        df[var_col] = pd.to_numeric(df[var_col], errors="coerce")

        ctrl_mask = df["Group"].astype(str).str.upper().str.contains("CTRL")
        ctrl_mean = df.loc[ctrl_mask, var_col].mean()

        if pd.isna(ctrl_mean) or ctrl_mean == 0:
            print(f"  [WARN] '{sheet_name}' — CTRL mean is {ctrl_mean}, "
                  "skipping normalisation")
            df[norm_col] = np.nan
        else:
            df[norm_col] = df[var_col] / ctrl_mean
            print(f"  [{sheet_name}]  CTRL mean = {ctrl_mean:.4f} → added '{norm_col}'")

        # ── Collect stats per group ───────────────────────────────────────
        for grp in sort_groups(df["Group"].dropna().unique().tolist()):
            subset_raw  = df.loc[df["Group"] == grp, var_col].dropna()
            subset_norm = df.loc[df["Group"] == grp, norm_col].dropna()
            stats_rows.append({
                "Sheet":           sheet_name,
                "Group":           grp,
                "N":               len(subset_raw),
                "Mean (original)": round(subset_raw.mean(), 4)  if len(subset_raw)  else "",
                "SD (original)":   round(subset_raw.std(ddof=1), 4) if len(subset_raw) > 1 else "",
                "Mean (normalized)": round(subset_norm.mean(), 4) if len(subset_norm) else "",
                "SD (normalized)":   round(subset_norm.std(ddof=1), 4) if len(subset_norm) > 1 else "",
            })

        df.to_excel(writer, sheet_name=sheet_name, index=False)

    # ── Stats Summary sheet (last tab) ────────────────────────────────────
    if stats_rows:
        stats_df = pd.DataFrame(stats_rows, columns=[
            "Sheet", "Group", "N",
            "Mean (original)", "SD (original)",
            "Mean (normalized)", "SD (normalized)",
        ])
        stats_df.to_excel(writer, sheet_name="Stats Summary", index=False)
        print("  Added 'Stats Summary' sheet")

print(f"  Saved: {calc_file.name}\n")

# -------------------------------------------------------
# STEP 4: Parse data_normalized.xlsx for plotting
# -------------------------------------------------------
xls         = pd.ExcelFile(calc_file)
sheets_info = defaultdict(dict)

for sheet_name in xls.sheet_names:
    if sheet_name == "Stats Summary":
        continue
    m = SHEET_PATTERN.match(sheet_name)
    if not m:
        continue

    marker  = m.group(1).lower()
    rep_num = int(m.group(2))
    var_num = int(m.group(3))

    header = pd.read_excel(calc_file, sheet_name=sheet_name, nrows=0)
    vcols  = [c for c in header.columns if c.strip().lower() not in FIXED_COLS]
    if not vcols:
        continue

    norm_cols = [c for c in vcols if re.match(r"(?i)^normalized", c.strip())]
    chosen    = norm_cols[0] if norm_cols else vcols[0]

    sheets_info[(marker, var_num)][rep_num] = (sheet_name, chosen)

# -------------------------------------------------------
# STEP 5: Violin plot helper  (no stats box on plot)
# -------------------------------------------------------
def draw_violin(data_list, group_labels, y_label, title, save_path, marker):
    # FIX 1: CTRL left, KO right
    order        = sort_groups(group_labels)
    idx_map      = {g: group_labels.index(g) for g in order}
    data_list    = [data_list[idx_map[g]] for g in order]
    group_labels = order

    # FIX 3: correct marker name in axis labels
    group_labels = fix_group_labels(group_labels, marker)

    fig, ax = plt.subplots(figsize=(4.2, 4.8))

    parts = ax.violinplot(data_list, showmeans=False, showmedians=True, widths=0.8)

    for body, g in zip(parts["bodies"], group_labels):
        body.set_facecolor(get_group_color(g))
        body.set_edgecolor("black")
        body.set_linewidth(0.8)
        body.set_alpha(0.85)

    for k in ["cmedians", "cbars", "cmins", "cmaxes"]:
        if k in parts:
            parts[k].set_edgecolor("black")

    # Mean dot + SD error bar (vertical line with caps)
    for i, (g, vals) in enumerate(zip(group_labels, data_list), start=1):
        mean_v = vals.mean()
        sd_v   = vals.std(ddof=1)
        ax.errorbar(i, mean_v, yerr=sd_v,
                    fmt="o", color="black",
                    markersize=4, markeredgecolor="white", markeredgewidth=0.5,
                    ecolor="black", elinewidth=1.2, capsize=4, capthick=1.2,
                    zorder=5)

    ax.set_xticks(range(1, len(group_labels) + 1))
    ax.set_xticklabels(group_labels, rotation=20, ha="right")
    ax.set_ylabel(y_label)
    ax.set_xlabel("")
    ax.set_title(title, fontsize=9, pad=6)
    ax.grid(axis="y", linestyle="--", linewidth=0.5, alpha=0.2)

    plt.tight_layout()
    plt.savefig(save_path, dpi=600, bbox_inches="tight")
    plt.close()
    print(f"  Saved: {save_path.name}")

# -------------------------------------------------------
# STEP 6: Main plotting loop
# -------------------------------------------------------
for (marker, var_num), replicates in sorted(sheets_info.items()):

    marker_folder = output_folder / marker.lower()
    marker_folder.mkdir(exist_ok=True)

    combined = defaultdict(list)
    y_label  = ""

    for rep_num, (sheet_name, value_col) in sorted(replicates.items()):

        df = pd.read_excel(calc_file, sheet_name=sheet_name)
        df[value_col] = pd.to_numeric(df[value_col], errors="coerce")
        df = df.dropna(subset=["Group", value_col])

        y_label   = clean_label(value_col)
        groups    = list(df["Group"].unique())
        data_list = [df.loc[df["Group"] == g, value_col].values for g in groups]

        for g, vals in zip(groups, data_list):
            combined[g].extend(vals.tolist())

        title     = f"{marker.upper()}  —  Replicate {rep_num}"
        save_path = marker_folder / f"{marker.lower()}_V{var_num}_R{rep_num}.png"

        print(f"[{marker.upper()}] Variable {var_num} — Replicate {rep_num}")
        draw_violin(data_list, groups, y_label, title, save_path, marker)

    groups    = list(combined.keys())
    data_list = [np.array(combined[g]) for g in groups]

    title     = f"{marker.upper()}  —  All replicates combined"
    save_path = marker_folder / f"{marker.lower()}_V{var_num}_all_replicates.png"

    print(f"[{marker.upper()}] Variable {var_num} — All replicates combined")
    draw_violin(data_list, groups, y_label, title, save_path, marker)

print("\nDone:", output_folder)