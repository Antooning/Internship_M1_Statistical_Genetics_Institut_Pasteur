from pathlib import Path
from itertools import combinations
import json
import textwrap

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.offsetbox import TextArea, VPacker, AnnotationBbox
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd
from scipy.stats import norm, pearsonr
from adjustText import adjust_text


# =============================================================================
# CONFIGURATION: INPUTS / OUTPUTS
# =============================================================================

BASE_DIR = Path(
    "/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926"
)
VARIANT_DIR = BASE_DIR / "output_variants_in_genes_290926"

MERGED_FILE = (
    VARIANT_DIR / "merging_variants_and_targets_290926"
    / "merged_variants_in_genes_290926.tsv"
)
CLUMP_FILES = {
    "EUR": (
        BASE_DIR / "LD_clumping_results_290926/per_ancestry_290926"
        / "EUR_290926/LD_clumping_EUR_5e-8_290926.clumped"
    ),
}
TARGET_FILE = Path(
    "/pasteur/helix/projects/GGS_JASS/WKD_Antonin/MORPH/data/"
    "3-target_hypertension/Data_target_hypertension_with_chrom_and_pos.tsv"
)
COCHRAN_FILE = (
    VARIANT_DIR / "cochran_test_res_merged_variants_in_genes_290926"
    / "res_cochran_ancestry_merged_variants_in_genes_290926.tsv"
)
FST_FILE = (
    VARIANT_DIR / "fst_results_290926"
    / "merged_variants_in_genes_with_fst_290926.tsv"
)
OUTPUT_DIR = VARIANT_DIR / "integration_with_LD_clumping_290926"
OUTPUT_TAG = "5e-8_290926"

# Input column names
ID = "rsID"
CLUMP_ID = "SNP"
TARGET_ID = "protein_ID"
DRUG = "pref_name"
TARGET_NAME = "pref_name-2"
GENE_NAME = "GeneName"
FLAGS = ["withdrawn_flag", "black_box_warning", "max_phase_for_ind"]
TARGET_COLUMNS = [DRUG, TARGET_NAME, GENE_NAME] + FLAGS

KEEP_ONLY_MATCHING_ALLELES = True
INCLUDE_GENES_WITHOUT_LEAD = True
ANCESTRIES = ["EUR", "AFR", "EAS", "AMR"]
DPI = 300
I2_UNIT = ""  # Use "%" only if I2 is expressed on a 0–100 scale

# Barplot
SHOW_ZERO_BAR = True
TARGET_SYMBOLS = {}  # Optional: {"O00519": "FAAH"}
SEGMENT_FONTSIZE = 7

# Scatterplots
SCATTER_SE_MULTIPLIER = 1.0
SCATTER_P_THRESHOLD = None
SCATTER_SHOW_REGRESSION = True
SCATTER_FIGURE_WIDTH = 8.3
SCATTER_AXIS_SIZE = 6.4
SCATTER_LABEL_FONTSIZE = 14
SCATTER_LEGEND_FONTSIZE = 14
SCATTER_STATS_FONTSIZE = 15
METADATA_FONTSIZE = 9
METADATA_WRAP_WIDTH = 90
RANDOM_SEED = 42

# Forest plot
FOREST_SE_MULTIPLIER = 1.0
FOREST_FIGURE_WIDTH = 9
FOREST_HEIGHT_PER_VARIANT = 0.75
FOREST_SHOW_TARGETS = True
ANCESTRY_COLORS = {
    "EUR": "#0072B2", "AFR": "#D55E00",
    "EAS": "#009E73", "AMR": "#CC79A7",
}


# =============================================================================
# FUNCTIONS: GENERAL UTILITIES
# =============================================================================

def read_table(path, columns=None, sep="\t"):
    """Read text columns, strip whitespace and validate required columns."""
    kwargs = {} if columns is None else {"usecols": lambda c: c in columns}
    df = pd.read_csv(
        path, sep=sep, dtype=str, na_values=["NA", "NaN", ""], **kwargs
    )
    missing = set(columns or []) - set(df.columns)
    if missing:
        raise ValueError(f"{path}: missing columns {sorted(missing)}")
    for column in df.columns:
        df[column] = df[column].str.strip().replace("", pd.NA)
    return df


def collapse_unique(df, keys, values, ignore_conflicts=False):
    """Collapse repeated annotations; reject or exclude conflicting keys."""
    df = df.dropna(subset=keys).copy()
    conflicts = df.groupby(keys)[values].nunique().gt(1).any(axis=1)
    bad = conflicts[conflicts].index
    if len(bad):
        if not ignore_conflicts:
            raise ValueError(f"Conflicting values for {list(bad[:10])}")
        print(f"[WARNING] Annotations ignored for {len(bad)} ambiguous IDs.")
        index = (
            pd.Index(df[keys[0]]) if len(keys) == 1
            else pd.MultiIndex.from_frame(df[keys])
        )
        df = df.loc[~index.isin(bad)]
    return df.groupby(keys, as_index=False)[values].first()


def number(value):
    """Format a number with three significant digits, or NA if missing."""
    return "NA" if pd.isna(value) else f"{float(value):.3g}"


def value(value_):
    """Convert a value to text, displaying NA when it is missing."""
    return "NA" if value_ is None or pd.isna(value_) else str(value_)


def save_plot(fig, path, tight=True):
    """Save a PNG and release its memory."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(
        path, dpi=DPI, facecolor="white",
        bbox_inches="tight" if tight else None,
    )
    plt.close(fig)
    print(f"[INFO] Plot saved: {path}")


def normalize_chr(series):
    """
    Standardize chromosome names for coordinate checks.
    For example, chr1 becomes 1, and 23 becomes X.
    """
    return (
        series.astype("string").str.upper()
        .str.replace(r"^CHR", "", regex=True)
        .str.replace(r"\.0$", "", regex=True)
        .replace({"23": "X", "24": "Y"})
    )


# =============================================================================
# FUNCTIONS: MERGED DATA / CLUMPING
# =============================================================================

def load_merged():
    """
    Load variants associated with therapeutic target windows.
    Optionally remove rows whose alleles mismatch the gnomAD alleles.
    """
    df = read_table(MERGED_FILE)
    required = {ID, "GENE"}
    if not required.issubset(df.columns):
        raise ValueError(f"Merged file must contain {sorted(required)}")
    df = df.dropna(subset=[ID, "GENE"])
    if KEEP_ONLY_MATCHING_ALLELES:
        if "ALLELE_ORIENTATION" not in df:
            raise ValueError("Missing ALLELE_ORIENTATION column.")
        before = len(df)
        df = df.loc[df["ALLELE_ORIENTATION"] != "mismatch"].copy()
        print(f"[INFO] {before - len(df)} mismatch rows removed.")
    return df


def annotate_clumping(path, ancestry, merged):
    """
    Match clumping leads to the merged table using rsID.
    Keep every target association and check chromosome/position consistency.
    """
    clump = read_table(path, sep=r"\s+")
    if CLUMP_ID not in clump:
        raise ValueError(f"{path}: missing {CLUMP_ID}")
    clump = clump.dropna(subset=[CLUMP_ID]).add_prefix("CLUMP_")
    clump.insert(0, "CLUMP_ANCESTRY", ancestry)

    if "CLUMP_SP2" in clump:
        clump["CLUMP_N_SP2"] = clump["CLUMP_SP2"].apply(
            lambda s: 0 if pd.isna(s) or s.upper() == "NONE"
            else len([item for item in s.split(",") if item.strip()])
        )

    hits = clump.merge(
        merged, left_on=f"CLUMP_{CLUMP_ID}", right_on=ID, how="inner"
    )
    hits["N_GENES_FOR_LEAD"] = hits.groupby(ID)["GENE"].transform("nunique")

    if {"CLUMP_CHR", "CHR"}.issubset(hits.columns):
        hits["SAME_CHR"] = normalize_chr(hits["CLUMP_CHR"]).eq(
            normalize_chr(hits["CHR"])
        )
    if {"CLUMP_BP", "POS"}.issubset(hits.columns):
        bp = pd.to_numeric(hits["CLUMP_BP"], errors="coerce")
        pos = pd.to_numeric(hits["POS"], errors="coerce")
        hits["SAME_POS"] = bp.eq(pos).where(bp.notna() & pos.notna())

    print(
        f"[RESULT] {ancestry}: {hits[ID].nunique()} / "
        f"{clump[f'CLUMP_{CLUMP_ID}'].nunique()} leads matched."
    )
    return hits


# =============================================================================
# FUNCTIONS: ADDITIONAL ANNOTATIONS
# =============================================================================

def load_numeric_annotations(path, id_column, mapping, ignore_conflicts=False):
    """
    Load and rename numerical annotations, then check repeated rsIDs.
    Invalid numbers raise an error; conflicting annotations may be excluded.
    """
    df = read_table(path, [id_column] + list(mapping))
    df = df.rename(columns={id_column: ID, **mapping})
    for column in mapping.values():
        numeric = pd.to_numeric(df[column], errors="coerce")
        invalid = df[column].notna() & (
            numeric.isna() | ~np.isfinite(numeric)
        )
        if invalid.any():
            raise ValueError(f"{path}: invalid numerical values in {column}")
        df[column] = numeric
    return collapse_unique(
        df, [ID], list(mapping.values()), ignore_conflicts
    )


def enrich_leads(found):
    """
    Add drug/target records, Cochran statistics and global FST.
    Ambiguous FST annotations become missing values without removing variants.
    """
    targets = read_table(TARGET_FILE, [TARGET_ID] + TARGET_COLUMNS)
    targets = targets.dropna(subset=[TARGET_ID]).drop_duplicates()
    rows = []
    for target, group in targets.groupby(TARGET_ID):
        records = group[TARGET_COLUMNS].astype(object)
        records = records.where(records.notna(), None).to_dict("records")
        rows.append({
            "GENE": target,
            "TARGET_RECORDS_JSON": json.dumps(records, ensure_ascii=False),
        })
    targets = pd.DataFrame(rows, columns=["GENE", "TARGET_RECORDS_JSON"])

    cochran = load_numeric_annotations(
        COCHRAN_FILE, "ID", {"p_Q": "META_p_Q", "I2": "META_I2"}
    )
    fst = load_numeric_annotations(
        FST_FILE, ID, {"FST_global": "META_FST_global"},
        ignore_conflicts=True,
    )
    for table, key in [(targets, "GENE"), (cochran, ID), (fst, ID)]:
        collisions = (set(table.columns) - {key}) & set(found.columns)
        if collisions:
            raise ValueError(f"Existing annotation columns: {sorted(collisions)}")
        found = found.merge(table, on=key, how="left", validate="many_to_one")
    return found


def target_records(rows):
    """Yield one target and its complete drug records per association."""
    associations = rows[["GENE", "TARGET_RECORDS_JSON"]].drop_duplicates()
    for _, row in associations.sort_values("GENE").iterrows():
        records = (
            [] if pd.isna(row["TARGET_RECORDS_JSON"])
            else json.loads(row["TARGET_RECORDS_JSON"])
        )
        yield row["GENE"], records


def metadata_lines(rows):
    """Group drugs sharing the same flags without losing their associations."""
    lines = []
    for target, records in target_records(rows):
        names = sorted({r[TARGET_NAME] for r in records if r.get(TARGET_NAME)})
        genes = sorted({r[GENE_NAME] for r in records if r.get(GENE_NAME)})
        lines += [
            (f"Target: {target} | {'; '.join(names) or 'NA'}", False),
            (f"GeneName: {'; '.join(genes) or 'NA'}", True),
        ]
        groups = {}
        for record in records:
            flags = tuple(value(record.get(c)) for c in FLAGS)
            groups.setdefault(flags, set()).add(value(record.get(DRUG)))
        for flags, drugs in sorted(groups.items()):
            lines += [
                (f"Drugs: {'; '.join(sorted(drugs))}", False),
                (
                    f"withdrawn: {flags[0]} | black box: {flags[1]} "
                    f"| max phase: {flags[2]}", False,
                ),
            ]
    row = rows.iloc[0]
    lines.append((
        f"Cochran p_Q: {number(row['META_p_Q'])} | "
        f"I²: {number(row['META_I2'])}{I2_UNIT} | "
        f"FST global: {number(row['META_FST_global'])}", False,
    ))
    return lines


# =============================================================================
# FUNCTIONS: SUMMARY / SHARED BETA PREPARATION
# =============================================================================

def summarise_targets(found, merged):
    """
    Count unique lead rsIDs per target and clumping ancestry.
    Optionally include targets without leads, using the filtered merged table.
    """
    keys = ["CLUMP_ANCESTRY", "GENE"]
    summary = found.groupby(keys)[ID].agg(
        N_LEADS="nunique",
        LEADS=lambda s: ",".join(sorted(s.unique())),
    )
    if INCLUDE_GENES_WITHOUT_LEAD:
        index = pd.MultiIndex.from_product(
            [list(CLUMP_FILES), sorted(merged["GENE"].unique())], names=keys
        )
        summary = summary.reindex(index)
    summary = summary.reset_index()
    summary["N_LEADS"] = summary["N_LEADS"].fillna(0).astype(int)
    return summary.sort_values(
        keys[:1] + ["N_LEADS", "GENE"], ascending=[True, False, True]
    )


def prepare_betas(found, ancestries, require_all=False, p_threshold=None):
    """
    Prepare one validated beta/SE record per unique rsID.
    Scatterplots require all requested ancestries; the forest plot requires one.
    """
    used = [
        a for a in ancestries
        if {f"beta_{a}", f"SE_{a}"}.issubset(found.columns)
    ]
    if require_all and len(used) != len(ancestries):
        print(f"[WARNING] Missing beta/SE columns for {ancestries}.")
        return pd.DataFrame(), used
    if not used:
        return pd.DataFrame(), used

    columns = [f"{stat}_{a}" for a in used for stat in ["beta", "SE"]]
    if p_threshold is not None:
        z_columns = [f"Z_{a}" for a in used]
        if not set(z_columns).issubset(found.columns):
            print(f"[WARNING] Missing Z columns for {ancestries}.")
            return pd.DataFrame(), used
        columns += z_columns

    df = found[[ID] + columns].copy()
    df[columns] = df[columns].apply(pd.to_numeric, errors="coerce")
    df = collapse_unique(df, [ID], columns)

    valid = []
    for ancestry in used:
        b, s = f"beta_{ancestry}", f"SE_{ancestry}"
        ok = np.isfinite(df[b]) & np.isfinite(df[s]) & df[s].ge(0)
        df.loc[~ok, [b, s]] = np.nan
        valid.append(ok)

    mask = pd.concat(valid, axis=1)
    df = df.loc[mask.all(axis=1) if require_all else mask.any(axis=1)]

    if p_threshold is not None:
        significant = [
            2 * norm.sf(np.abs(df[f"Z_{a}"])) < p_threshold for a in used
        ]
        df = df.loc[np.logical_or.reduce(significant)]
    return df.sort_values(ID).reset_index(drop=True), used


# =============================================================================
# FUNCTIONS: STACKED BARPLOT
# =============================================================================

def plot_distribution(summary, ancestry):
    """
    Plot how many targets have 0, 1, 2, ... unique lead variants.
    Positive bars contain one segment per target; the zero bar may be truncated.
    """
    sub = summary.loc[summary["CLUMP_ANCESTRY"] == ancestry]
    if sub.empty:
        return
    counts = sub["N_LEADS"].value_counts()
    start = 0 if INCLUDE_GENES_WITHOUT_LEAD and SHOW_ZERO_BAR else 1
    xs = list(range(start, int(sub["N_LEADS"].max()) + 1))
    if not xs:
        return

    max_stack = max(counts.drop(index=0, errors="ignore").max(), 1) \
        if (sub["N_LEADS"] > 0).any() else 1
    ymax = max_stack * 1.15 + 0.5
    fig, ax = plt.subplots(
        figsize=(max(6, 1.3 * len(xs)), max(5, 0.35 * max_stack + 2))
    )
    cmap, color_index, truncated = plt.get_cmap("tab20"), 0, False
    for n in xs:
        if n == 0:
            count = int(counts.get(0, 0))
            height = min(count, ymax * 0.88)
            truncated = count > height
            ax.bar(0, height, color="lightgrey", edgecolor="black")
            ax.text(0, height + 0.1, f"{count}{'*' if truncated else ''}",
                    ha="center", fontweight="bold")
            continue
        genes = sorted(sub.loc[sub["N_LEADS"] == n, "GENE"])
        for i, gene in enumerate(genes):
            color = cmap(color_index % cmap.N)
            luminance = np.dot(color[:3], [0.299, 0.587, 0.114])
            label = f"{gene} ({TARGET_SYMBOLS[gene]})" \
                if gene in TARGET_SYMBOLS else gene
            ax.bar(n, 1, bottom=i, color=color, edgecolor="white")
            ax.text(n, i + 0.5, label, ha="center", va="center",
                    fontsize=SEGMENT_FONTSIZE,
                    color="black" if luminance > 0.5 else "white")
            color_index += 1
        if genes:
            ax.text(n, len(genes) + 0.1, str(len(genes)), ha="center")
    ax.set(xticks=xs, ylim=(0, ymax),
           xlabel="Number of lead variants per target", ylabel="Number of targets",
           title=f"{ancestry}: lead variants per target")
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    ax.spines[["top", "right"]].set_visible(False)
    if truncated:
        fig.text(0.5, 0.01, "* Zero-lead bar truncated; actual count shown.",
                 ha="center", fontsize=8)
    fig.tight_layout(rect=(0, 0.04 if truncated else 0, 1, 1))
    save_plot(fig, OUTPUT_DIR / f"barplot_leads_per_gene_{ancestry}_{OUTPUT_TAG}.png")


# =============================================================================
# FUNCTIONS: SCATTERPLOT METADATA LAYOUT
# =============================================================================

def build_metadata_panel(points, associations, colors, fig, available_width):
    """
    Build a single metadata column below the scatterplot.
    Measure rendered text and adjust wrapping to fit the fixed figure width.
    """
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for width in range(METADATA_WRAP_WIDTH, 9, -2):
        cards = []
        for rsid in points[ID]:
            children = [TextArea(
                f"●  {rsid}", textprops={
                    "fontsize": 10, "fontweight": "bold", "color": colors[rsid]
                }
            )]
            for text, italic in metadata_lines(associations[rsid]):
                for part in textwrap.wrap(
                    text, width=width, break_on_hyphens=False
                ) or [""]:
                    children.append(TextArea(part, textprops={
                        "fontsize": METADATA_FONTSIZE,
                        "fontstyle": "italic" if italic else "normal",
                        "color": "#222222",
                    }))
            cards.append(VPacker(children=children, align="left", pad=0, sep=3))
        panel = VPacker(children=cards, align="left", pad=0, sep=14)
        panel.set_figure(fig)
        bounds = panel.get_window_extent(renderer)
        if bounds.width / fig.dpi <= available_width:
            return panel, bounds.height / fig.dpi
    raise ValueError("Metadata do not fit: increase figure width or reduce font size.")


# =============================================================================
# FUNCTIONS: SCATTERPLOTS
# =============================================================================

def plot_scatterplots(found):
    """
    Compare ancestry pairs using beta estimates and horizontal/vertical SE bars.
    Show Pearson correlation, optional regression and metadata below each plot.
    """
    if found.empty:
        return
    if SCATTER_SE_MULTIPLIER <= 0:
        raise ValueError("SCATTER_SE_MULTIPLIER must be > 0.")
    if SCATTER_FIGURE_WIDTH < SCATTER_AXIS_SIZE + 1.2:
        raise ValueError("Scatterplot figure width is too small.")

    cmap = plt.get_cmap("tab20")
    colors = {r: cmap(i % cmap.N) for i, r in enumerate(sorted(found[ID].unique()))}
    associations = dict(tuple(found.groupby(ID)))

    for a, b in combinations(ANCESTRIES, 2):
        points, _ = prepare_betas(
            found, [a, b], require_all=True,
            p_threshold=SCATTER_P_THRESHOLD,
        )
        if points.empty:
            continue
        x, y = (points[f"beta_{c}"].to_numpy(float) for c in [a, b])
        ex, ey = (
            SCATTER_SE_MULTIPLIER * points[f"SE_{c}"].to_numpy(float)
            for c in [a, b]
        )
        available = len(points) >= 2 and np.ptp(x) > 0 and np.ptp(y) > 0
        rho, p = pearsonr(x, y) if available else (np.nan, np.nan)
        low, high = min((x-ex).min(), (y-ey).min(), 0), \
                    max((x+ex).max(), (y+ey).max(), 0)
        margin = max((high-low) * 0.18, 0.001)
        limits = (low-margin, high+margin)

        width, size = SCATTER_FIGURE_WIDTH, SCATTER_AXIS_SIZE
        fig = plt.figure(figsize=(width, 10), dpi=100)
        panel, panel_height = build_metadata_panel(
            points, associations, colors, fig, width - 1
        )
        height = size + panel_height + 2.65
        fig.set_size_inches(width, height)
        bottom = height - 0.95 - size
        ax = fig.add_axes([0.95/width, bottom/height, size/width, size/height])

        fig.text(0.5, (height-0.2)/height, f"Lead variants: {a} vs {b}",
                 ha="center", va="top", fontsize=14, fontweight="bold")
        subtitle = f"{len(points)} unique variants | Error bars: ±{SCATTER_SE_MULTIPLIER:g} SE"
        if SCATTER_P_THRESHOLD is not None:
            subtitle += f"\np < {SCATTER_P_THRESHOLD:g} in at least one ancestry"
        fig.text(0.5, (height-0.53)/height, subtitle,
                 ha="center", va="top", fontsize=9)

        texts = []
        for i, rsid in enumerate(points[ID]):
            ax.errorbar(
                x[i], y[i], xerr=ex[i], yerr=ey[i], fmt="o",
                color=colors[rsid], markersize=6, capsize=3,
                elinewidth=1, alpha=0.9, zorder=3,
            )
            texts.append(ax.text(
                x[i], y[i] + (limits[1]-limits[0])*0.025, rsid,
                fontsize=SCATTER_LABEL_FONTSIZE, color=colors[rsid],
                ha="center", va="bottom",
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=0.8),
            ))
        ax.axhline(0, color="grey", lw=0.8, alpha=0.5)
        ax.axvline(0, color="grey", lw=0.8, alpha=0.5)
        ax.plot(limits, limits, ":", color="#888888", label="Identity: βy = βx")
        if SCATTER_SHOW_REGRESSION and available:
            slope, intercept = np.polyfit(x, y, 1)
            xx = np.linspace(x.min(), x.max(), 100)
            ax.plot(xx, intercept+slope*xx, "--", color="#222222",
                    label="Linear regression")
        ax.set(xlim=limits, ylim=limits, xlabel=f"β ({a})", ylabel=f"β ({b})")
        ax.set_aspect("equal", adjustable="box")
        ax.grid(alpha=0.16)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
        legend = ax.legend(
            loc="upper left",
            fontsize=SCATTER_LEGEND_FONTSIZE,
            framealpha=0.95,
            borderpad=0.6,
            labelspacing=0.5,
            handlelength=2.5,
        )
        stats = f"Pearson ρ = {rho:.3f}\np = {p:.3g}" \
            if available else "Pearson ρ: not estimable"
        stats_box = ax.text(
            0.97, 0.03,
            f"{stats}\nn = {len(points)}",
            transform=ax.transAxes,
            ha="right",
            va="bottom",
            fontsize=SCATTER_STATS_FONTSIZE,
            linespacing=1.3,
            zorder=7,
            bbox={
                "boxstyle": "round,pad=0.5",
                "facecolor": "white",
                "edgecolor": "#cccccc",
                "alpha": 0.95,
            },
        )
        

        title_y = bottom - 0.9
        fig.text(0.55/width, title_y/height,
                 "Therapeutic targets and variant annotations",
                 va="top", fontsize=11, fontweight="bold")
        info_ax = fig.add_axes([0.55/width, 0.4/height,
                                (width-1)/width, panel_height/height])
        info_ax.axis("off")
        info_ax.add_artist(AnnotationBbox(
            panel, (0, 1), xycoords=info_ax.transAxes,
            box_alignment=(0, 1), frameon=False, pad=0,
            annotation_clip=False,
        ))

        fig.canvas.draw()
        np.random.seed(RANDOM_SEED)
        adjust_text(
            texts,
            x=np.concatenate([x, x-ex, x+ex, x, x]),
            y=np.concatenate([y, y, y, y-ey, y+ey]),
            target_x=x, target_y=y, objects=[legend, stats_box], ax=ax,
            ensure_inside_axes=True, expand_axes=False,
            expand=(1.15, 1.3), force_text=(0.4, 0.6),
            force_static=(0.2, 0.4), force_pull=(0.01, 0.01),
            iter_lim=1000,
            arrowprops=dict(arrowstyle="-", color="#777777", lw=0.7),
        )
        save_plot(
            fig, OUTPUT_DIR / "scatterplots_with_LD_clumping_all_info"
            / f"scatter_beta_{a}_{b}_{OUTPUT_TAG}.png", tight=False,
        )
        print(f"[INFO] {a} vs {b}: n={len(points)}, ρ={rho:.3g}, p={p:.3g}")


# =============================================================================
# FUNCTIONS: FOREST PLOT
# =============================================================================

def forest_labels(points, found):
    """
    Build rsID labels followed by UniProt ID / italic gene name.
    Gene names come from TARGET_FILE rather than VEP annotations.
    """
    groups = dict(tuple(found.groupby(ID)))
    labels = []
    for rsid in points[ID]:
        lines = [rsid]
        if FOREST_SHOW_TARGETS:
            for target, records in target_records(groups[rsid]):
                genes = sorted({r[GENE_NAME] for r in records if r.get(GENE_NAME)})
                italic = []
                for gene in genes:
                    escaped = gene.replace("_", r"\_").replace(" ", r"\ ")
                    italic.append(rf"$\mathit{{{escaped}}}$")
                lines.append(f"Target: {target} / {', '.join(italic) or 'NA'}")
        labels.append("\n".join(lines))
    return labels


def plot_forest(found):
    """
    Plot ancestry-specific beta estimates and horizontal SE bars per rsID.
    Missing estimates are omitted separately; no pooled effect is calculated.
    """
    if found.empty:
        return
    if FOREST_SE_MULTIPLIER <= 0:
        raise ValueError("FOREST_SE_MULTIPLIER must be > 0.")
    points, used = prepare_betas(found, ANCESTRIES)
    if points.empty:
        return
    used = [a for a in used if points[f"beta_{a}"].notna().any()]
    n = len(points)
    fig, ax = plt.subplots(figsize=(
        FOREST_FIGURE_WIDTH, max(5, FOREST_HEIGHT_PER_VARIANT*n + 2)
    ))
    centers = np.arange(n)
    offsets = np.linspace(-0.27, 0.27, len(used)) if len(used) > 1 else [0]
    for i in range(0, n, 2):
        ax.axhspan(i-0.5, i+0.5, color="#F2F4F7", zorder=0)

    lows, highs = [], []
    for offset, ancestry in zip(offsets, used):
        beta = points[f"beta_{ancestry}"].to_numpy(float)
        se = points[f"SE_{ancestry}"].to_numpy(float)
        valid = np.isfinite(beta) & np.isfinite(se)
        error = FOREST_SE_MULTIPLIER * se[valid]
        ax.errorbar(
            beta[valid], centers[valid]+offset, xerr=error, fmt="o",
            color=ANCESTRY_COLORS.get(ancestry, "#555555"),
            markersize=5, elinewidth=1.3, capsize=3,
            markeredgecolor="white", markeredgewidth=0.5,
            label=ancestry, zorder=3,
        )
        lows.extend(beta[valid]-error)
        highs.extend(beta[valid]+error)

    low, high = min(min(lows), 0), max(max(highs), 0)
    margin = max((high-low)*0.1, 0.001)
    ax.axvline(0, color="#555555", ls="--", lw=1)
    ax.set(
        xlim=(low-margin, high+margin), ylim=(n-0.5, -0.5),
        yticks=centers, xlabel=f"β ± {FOREST_SE_MULTIPLIER:g} SE",
    )
    ax.set_yticklabels(forest_labels(points, found), fontsize=9)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01),
              ncol=len(used), frameon=False, fontsize=9)
    ax.grid(axis="x", alpha=0.2)
    ax.set_axisbelow(True)
    ax.tick_params(axis="y", length=0, pad=8)
    ax.spines[["top", "right", "left"]].set_visible(False)
    fig.tight_layout()
    save_plot(fig, OUTPUT_DIR / f"forest_plot_lead_variants_{OUTPUT_TAG}.png")


# =============================================================================
# MAIN
# =============================================================================

def main():
    if not CLUMP_FILES:
        raise ValueError("CLUMP_FILES must contain at least one file.")
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Read variants and identify matched leads
    merged = load_merged()
    print(f"[INFO] {merged[ID].nunique()} rsIDs; {merged['GENE'].nunique()} targets.")
    found = pd.concat([
        annotate_clumping(path, ancestry, merged)
        for ancestry, path in CLUMP_FILES.items()
    ], ignore_index=True)

    # 2. Add annotations and sort by clumping p-value
    found = enrich_leads(found)
    if "CLUMP_P" in found:
        found = (
            found.assign(_P=pd.to_numeric(found["CLUMP_P"], errors="coerce"))
            .sort_values(["CLUMP_ANCESTRY", "_P"])
            .drop(columns="_P")
        )
    summary = summarise_targets(found, merged)

    # 3. Export the two tables
    for name, table in [
        ("lead_variants_found", found),
        ("summary_leads_per_gene", summary),
    ]:
        path = OUTPUT_DIR / f"{name}_{OUTPUT_TAG}.tsv"
        table.to_csv(path, sep="\t", index=False, na_rep="NA")
        print(f"[INFO] Table saved: {path}")

    # 4. Create plots
    for ancestry in CLUMP_FILES:
        plot_distribution(summary, ancestry)
    plot_scatterplots(found)
    plot_forest(found)


if __name__ == "__main__":
    main()