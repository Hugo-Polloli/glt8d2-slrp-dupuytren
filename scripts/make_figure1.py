"""Generate publication-grade 3-panel Figure 1 for the GLT8D2-Class II SLRP axis.

Run from the release root:
    uv run python scripts/make_figure1.py
"""
from pathlib import Path
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# Colorblind-safe Okabe-Ito palette
C_BLUE = "#0072B2"
C_VERMILION = "#D55E00"
C_TEAL = "#009E73"
C_ORANGE = "#E69F00"
C_GREY = "#6B7280"
C_DARK = "#1F2937"


def main() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.5,
        "axes.titlesize": 9.5,
        "axes.labelsize": 8.5,
        "xtick.labelsize": 8.0,
        "ytick.labelsize": 8.0,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#374151",
        "axes.linewidth": 0.8,
    })

    al = pd.read_csv(DATA / "glt8d2_allelic_series_3cohort.csv").set_index("variant")
    sc = pd.read_csv(DATA / "gse173252_glt8d2_slrp_trajectory.csv").set_index("gene")

    fig = plt.figure(figsize=(15.5, 9.0), dpi=300, facecolor="white")
    gs = fig.add_gridspec(2, 2, width_ratios=[1.08, 1.15], height_ratios=[1.08, 1.0], wspace=0.34, hspace=0.40)

    # =========================================================================
    # PANEL A: Forest plot + Height-expected vs Observed sub-panel (left column)
    # =========================================================================
    gs_a = gs[:, 0].subgridspec(2, 1, height_ratios=[3.35, 1.15], hspace=0.38)
    ax_a = fig.add_subplot(gs_a[0])
    ax_a2 = fig.add_subplot(gs_a[1])

    y24c = al.loc["12_104015054_T_C"]
    comm = al.loc["12_104021466_C_T"]
    lum = al.loc["12_91104254_G_A"]

    def ivw2(row, c1, c2):
        b1, s1 = float(row[f"b_{c1}"]), float(row[f"se_{c1}"])
        b2, s2 = float(row[f"b_{c2}"]), float(row[f"se_{c2}"])
        w1, w2 = 1.0 / (s1 * s1), 1.0 / (s2 * s2)
        bm = (w1 * b1 + w2 * b2) / (w1 + w2)
        sm = np.sqrt(1.0 / (w1 + w2))
        from scipy import stats as _st
        pm = float(2.0 * _st.norm.sf(abs(bm / sm)))
        return bm, sm, pm

    y24c_fm = ivw2(y24c, "DUP_FinnGenR12", "DUP_MVP_EUR")
    comm_fm = ivw2(comm, "DUP_FinnGenR12", "DUP_MVP_EUR")

    rows = [
        ("GLT8D2 Y24C (rs117801489, EAF 1.6-4.0%)", None, None, None, "header", None),
        ("Riesmeijer 2024 (incl. FG R6)", y24c["b_DUP_Riesmeijer"], y24c["se_DUP_Riesmeijer"], y24c["p_DUP_Riesmeijer"], "cohort", C_VERMILION),
        ("FinnGen R12 (DD)", y24c["b_DUP_FinnGenR12"], y24c["se_DUP_FinnGenR12"], y24c["p_DUP_FinnGenR12"], "cohort", C_VERMILION),
        ("MVP EUR (DD)", y24c["b_DUP_MVP_EUR"], y24c["se_DUP_MVP_EUR"], y24c["p_DUP_MVP_EUR"], "cohort", C_VERMILION),
        ("FG12+MVP Meta (non-overlap)", y24c_fm[0], y24c_fm[1], y24c_fm[2], "meta", C_VERMILION),
        ("Frozen Shoulder (twin)", y24c["b_FrozenShoulder_FG"], y24c["se_FrozenShoulder_FG"], y24c["p_FrozenShoulder_FG"], "twin", C_ORANGE),
        ("Carpal Tunnel (neg ctrl)", y24c["b_CTS_FinnGenR12"], y24c["se_CTS_FinnGenR12"], y24c["p_CTS_FinnGenR12"], "ctrl", C_GREY),
        ("", None, None, None, "spacer", None),
        ("GLT8D2 Fib eQTL/sQTL (rs11553764, r2<0.01)", None, None, None, "header", None),
        ("Riesmeijer 2024 (incl. FG R6)", comm["b_DUP_Riesmeijer"], comm["se_DUP_Riesmeijer"], comm["p_DUP_Riesmeijer"], "cohort", C_BLUE),
        ("FinnGen R12 (DD)", comm["b_DUP_FinnGenR12"], comm["se_DUP_FinnGenR12"], comm["p_DUP_FinnGenR12"], "cohort", C_BLUE),
        ("MVP EUR (DD)", comm["b_DUP_MVP_EUR"], comm["se_DUP_MVP_EUR"], comm["p_DUP_MVP_EUR"], "cohort", C_BLUE),
        ("FG12+MVP Meta (non-overlap)", comm_fm[0], comm_fm[1], comm_fm[2], "meta", C_BLUE),
        ("Frozen Shoulder (twin)", comm["b_FrozenShoulder_FG"], comm["se_FrozenShoulder_FG"], comm["p_FrozenShoulder_FG"], "twin", C_ORANGE),
        ("Carpal Tunnel (neg ctrl)", comm["b_CTS_FinnGenR12"], comm["se_CTS_FinnGenR12"], comm["p_CTS_FinnGenR12"], "ctrl", C_GREY),
        ("", None, None, None, "spacer", None),
        ("LUM R310C (rs191692991, FinnGen EAF 0.44%)", None, None, None, "header", None),
        ("FinnGen R12 (DD)", lum["b_DUP_FinnGenR12"], lum["se_DUP_FinnGenR12"], lum["p_DUP_FinnGenR12"], "meta", C_TEAL),
        ("Carpal Tunnel (neg ctrl)", lum["b_CTS_FinnGenR12"], lum["se_CTS_FinnGenR12"], lum["p_CTS_FinnGenR12"], "ctrl", C_GREY),
    ]

    ax_a.axvline(0.0, color="#9CA3AF", linestyle="--", linewidth=0.9, zorder=1)
    y_positions = np.arange(len(rows))[::-1]
    tick_ys, tick_lbls, tick_bold = [], [], []

    for y, (lbl, b, se, p, kind, col) in zip(y_positions, rows):
        if kind == "header":
            ax_a.text(-0.34, y, lbl, fontweight="bold", fontsize=8.1, color=C_DARK, va="center", ha="left")
        elif kind == "spacer":
            continue
        else:
            ci = 1.96 * se
            marker = "D" if kind == "meta" else ("s" if kind == "twin" else "o")
            ms = 6.0 if kind == "meta" else 4.6
            lw = 1.8 if kind == "meta" else 1.2
            ax_a.errorbar(b, y, xerr=ci, fmt=marker, color=col, ecolor=col, markersize=ms, elinewidth=lw, capsize=2.5, zorder=3)
            tick_ys.append(y)
            tick_lbls.append(lbl)
            tick_bold.append(kind == "meta")
            p_txt = f"p={p:.1e}" if p < 0.01 else f"p={p:.2f}"
            ax_a.text(0.99, y, f"{b:+.3f} ({p_txt})", fontsize=7.4, color=(col if kind == "meta" else "#374151"),
                      fontweight=("bold" if kind == "meta" else "normal"), va="center", ha="left")

    ax_a.set_xlim(-0.36, 1.46)
    ax_a.set_ylim(-0.8, len(rows) - 0.1)
    ax_a.set_yticks(tick_ys)
    ax_a.set_yticklabels(tick_lbls, fontsize=7.6)
    for tlbl, is_b in zip(ax_a.get_yticklabels(), tick_bold):
        if is_b:
            tlbl.set_fontweight("bold")
    ax_a.tick_params(axis="y", length=0, pad=5)
    ax_a.spines["left"].set_visible(False)
    ax_a.set_xticks([-0.2, 0.0, 0.2, 0.4, 0.6, 0.8])
    ax_a.set_xlabel("Log-odds ratio (beta, 95% CI)")
    ax_a.set_title("A. Non-overlapping GLT8D2 allelic series (FG12+MVP joint p=1.5e-6) & LUM R310C", loc="left", fontweight="bold", pad=8)

    # Sub-panel A2: Observed vs Height-Expected Dupuytren effect (non-overlapping FG12+MVP)
    labels_h = ["GLT8D2 Y24C\n(vs UKB Height)", "GLT8D2 Y24C\n(vs FG Height)", "LUM R310C\n(vs FG Height)"]
    exp_vals = [0.00306, 0.01009, 0.04262]
    obs_vals = [0.1600, 0.1600, 0.7198]
    ratios = ["52.4x\n(resid p=5.7e-5)", "15.9x\n(resid p=1.2e-4)", "16.9x\n(resid p=1.0e-9)"]
    x_h = np.arange(len(labels_h))
    w_h = 0.34
    ax_a2.bar(x_h - w_h / 2, exp_vals, width=w_h, color="#9CA3AF", label="Height-mediated expected")
    ax_a2.bar(x_h + w_h / 2, obs_vals, width=w_h, color=[C_VERMILION, C_VERMILION, C_TEAL], label="Observed Dupuytren beta")
    for xi, ov, rtxt in zip(x_h, obs_vals, ratios):
        ax_a2.text(xi + w_h / 2, ov + 0.03, rtxt, ha="center", va="bottom", fontsize=7.2, fontweight="bold", color=C_DARK)
    ax_a2.set_xticks(x_h)
    ax_a2.set_xticklabels(labels_h, fontsize=7.6)
    ax_a2.set_ylim(0, 0.98)
    ax_a2.set_ylabel("Dupuytren beta")
    ax_a2.legend(frameon=False, fontsize=7.3, loc="upper left")
    ax_a2.set_title("Height-mediation check (Height -> FG12 DD IVW b = +0.174, p = 1.6e-6)", loc="left", fontsize=8.4, fontweight="bold", pad=4)

    # =========================================================================
    # PANEL B: Y24C Proteome Specificity + TMD/SPPL3 Schematic (top-right)
    # =========================================================================
    gs_b = gs[0, 1].subgridspec(1, 2, width_ratios=[1.12, 1.08], wspace=0.14)
    ax_b = fig.add_subplot(gs_b[0])
    ax_b2 = fig.add_subplot(gs_b[1])

    p_items = [
        ("Plasma GLT8D2\n(UKB-PPP Olink)", +113.96, C_VERMILION, "p=1.1e-114"),
        ("CSF GLT8D2\n(Western 2026)", +45.70, C_VERMILION, "p=2.0e-46"),
        ("Plasma OMD\n(UKB-PPP Olink)", -57.13, C_BLUE, "p=7.4e-58"),
        ("Plasma OMD\n(Pietzner SomaScan)", -23.22, C_BLUE, "p=6.0e-24"),
        ("Plasma LUM\n(Pietzner SomaScan)", -14.52, C_BLUE, "p=3.0e-15"),
        ("Plasma FMOD\n(Pietzner SomaScan)", -14.22, C_BLUE, "p=6.0e-15"),
        ("~2,900 other UKB-PPP\n+ Lipids / CRP / IL-6", 0.0, C_GREY, "0 hits"),
    ]
    yp = np.arange(len(p_items))[::-1]
    vals = [x[1] for x in p_items]
    cols = [x[2] for x in p_items]
    ax_b.axvline(0, color="#374151", linewidth=0.8)
    ax_b.barh(yp, vals, color=cols, height=0.60, alpha=0.92)
    ax_b.set_yticks(yp)
    ax_b.set_yticklabels([x[0] for x in p_items], fontsize=7.3)
    ax_b.set_xlim(-142, 182)
    ax_b.set_xticks([-100, -50, 0, 50, 100, 150])
    ax_b.set_xlabel("Signed -log10(p)  [DOWN | UP]")
    for y, (_, v, col, ptxt) in zip(yp, p_items):
        if v > 0:
            ax_b.text(v + 4, y, ptxt, va="center", ha="left", fontsize=7.0, fontweight="bold", color=col)
        elif v < 0:
            ax_b.text(v - 4, y, ptxt, va="center", ha="right", fontsize=7.0, fontweight="bold", color=col)
        else:
            ax_b.text(5, y, ptxt, va="center", ha="left", fontsize=7.0, color=C_GREY, style="italic")
    ax_b.set_title("B. Y24C proteome specificity & Golgi shedding model", loc="left", fontweight="bold", pad=8)

    # Schematic in ax_b2: Type II Golgi membrane + GLT8D2 TMD 7-24 + Y24C + SPPL3 + catalytic pocket
    ax_b2.set_xlim(0, 10)
    ax_b2.set_ylim(0, 10.2)
    ax_b2.axis("off")

    # Golgi membrane bilayer
    mem = patches.FancyBboxPatch((0.3, 2.7), 9.4, 2.2, boxstyle="round,pad=0.1", facecolor="#FEF3C7", edgecolor="#D97706", linewidth=1.1)
    ax_b2.add_patch(mem)
    ax_b2.text(9.5, 4.65, "Golgi membrane", fontsize=6.7, color="#92400E", ha="right", va="top", fontweight="bold")
    ax_b2.text(0.45, 2.05, "Cytosol", fontsize=6.8, color=C_GREY, ha="left")
    ax_b2.text(0.25, 5.95, "Golgi\nlumen", fontsize=6.6, color=C_BLUE, ha="left", va="center", fontweight="bold")

    # GLT8D2 TMD helix (residues 7-24)
    tmd = patches.FancyBboxPatch((2.15, 2.45), 1.35, 2.75, boxstyle="round,pad=0.12", facecolor=C_BLUE, edgecolor=C_DARK, linewidth=1.0)
    ax_b2.add_patch(tmd)
    ax_b2.text(2.82, 3.82, "TMD\n7-24", color="white", fontsize=6.9, fontweight="bold", ha="center", va="center")
    # Cytosolic tail
    ax_b2.plot([2.82, 2.82], [1.65, 2.45], color=C_DARK, linewidth=2.0)
    ax_b2.text(2.82, 1.25, "N-term (1-6)", fontsize=6.5, ha="center", color=C_DARK)

    # Y24C mutation star at luminal exit
    ax_b2.scatter([2.82], [5.02], s=85, color=C_VERMILION, edgecolor="white", linewidth=0.9, zorder=5)
    ax_b2.annotate("Y24C exit (+0.70 kcal/mol)\nC20-X3-C24 (5.85 A)", xy=(3.15, 5.05), xytext=(4.35, 5.75),
                   fontsize=6.5, fontweight="bold", color=C_VERMILION,
                   arrowprops=dict(arrowstyle="->", color=C_VERMILION, lw=1.0))

    # SPPL3 protease in membrane
    sppl = patches.FancyBboxPatch((0.65, 3.05), 1.05, 1.55, boxstyle="round,pad=0.1", facecolor="#E5E7EB", edgecolor=C_DARK, linewidth=0.9)
    ax_b2.add_patch(sppl)
    ax_b2.text(1.17, 3.82, "SPPL3", fontsize=6.4, fontweight="bold", ha="center", va="center", color=C_DARK)
    ax_b2.annotate("", xy=(2.10, 4.35), xytext=(1.74, 4.15), arrowprops=dict(arrowstyle="->", color=C_VERMILION, lw=1.1))

    # Luminal catalytic domain
    ax_b2.plot([2.82, 2.82], [5.25, 7.25], color=C_DARK, linewidth=1.6, linestyle=":")
    cat = patches.FancyBboxPatch((0.45, 7.25), 9.1, 2.65, boxstyle="round,pad=0.18", facecolor="#EFF6FF", edgecolor=C_BLUE, linewidth=1.2)
    ax_b2.add_patch(cat)
    ax_b2.text(5.0, 9.45, "GLT8D2 Catalytic Domain (GT8, UDP-Gal)", fontsize=6.9, fontweight="bold", ha="center", color=C_BLUE)
    ax_b2.text(5.0, 8.75, "DxD: D156-D158 | +6 basic acceptor cleft", fontsize=6.5, ha="center", color=C_DARK)
    ax_b2.text(5.0, 7.82, "Y24C -> shed to plasma/CSF -> intra-Golgi LoF\n-> impaired OMD / LUM / FMOD maturation", fontsize=6.3, ha="center", color=C_VERMILION, fontweight="bold")

    # =========================================================================
    # PANEL C: GSE173252 Myofibroblast Trajectory & Co-expression (bottom-right)
    # =========================================================================
    ax_c = fig.add_subplot(gs[1, 1])

    genes_c = ["GLT8D2", "TPST2", "SPPL3", "LUM", "OMD", "GLT8D1"]
    x_c = np.arange(len(genes_c))
    w_c = 0.25

    sf_pct = [sc.loc[g, "sf_fib_pct"] for g in genes_c]
    dd_pct = [sc.loc[g, "dd_fib_pct"] for g in genes_c]
    myo_pct = [sc.loc[g, "dd_myofib_pct"] for g in genes_c]

    ax_c.bar(x_c - w_c, sf_pct, width=w_c, color="#93C5FD", edgecolor="white", label="SF_Fib (normal fascia)")
    ax_c.bar(x_c, dd_pct, width=w_c, color="#3B82F6", edgecolor="white", label="DD_Fib (Dupuytren fib)")
    ax_c.bar(x_c + w_c, myo_pct, width=w_c, color=C_VERMILION, edgecolor="white", label="DD_Myofib (pathogenic)")

    annots = {
        "GLT8D2": "+1.08\np=0.012",
        "TPST2": "+3.54\np<1e-4",
        "SPPL3": "33%+",
        "LUM": "coexpr\nOR=3.63*",
        "OMD": "coexpr\nOR=2.23*",
        "GLT8D1": "flat\np=0.77",
    }
    for xi, g in zip(x_c, genes_c):
        top = max(sc.loc[g, "sf_fib_pct"], sc.loc[g, "dd_fib_pct"], sc.loc[g, "dd_myofib_pct"])
        col_t = C_VERMILION if g in ("GLT8D2", "TPST2") else (C_BLUE if g in ("LUM", "OMD") else C_GREY)
        ax_c.text(xi, top + 2.5, annots[g], ha="center", va="bottom", fontsize=7.0, fontweight="bold", color=col_t)

    ax_c.set_xticks(x_c)
    ax_c.set_xticklabels(["GLT8D2", "TPST2", "SPPL3", "LUM", "OMD", "GLT8D1\n(paralog)"], fontsize=7.8)
    ax_c.set_ylim(0, 134)
    ax_c.set_yticks([0, 20, 40, 60, 80, 100])
    ax_c.set_ylabel("% Expressing cells (GSE173252)")
    ax_c.legend(frameon=False, fontsize=7.3, loc="upper right", ncol=1)
    ax_c.text(
        0.01, 0.97,
        "*Depth+donor-residualized DD_Myofib\n co-expression with GLT8D2:\n LUM p=1.1e-15; OMD p=2.0e-7",
        transform=ax_c.transAxes, fontsize=6.8, va="top", ha="left", color=C_DARK,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#F9FAFB", edgecolor="#D1D5DB", lw=0.7),
    )
    ax_c.set_title("C. Cell-autonomous myofibroblast induction & SLRP co-expression", loc="left", fontweight="bold", pad=8)

    fig.subplots_adjust(left=0.145, right=0.985, top=0.93, bottom=0.075)
    out_path = FIG_DIR / "figure1_glt8d2_slrp.png"
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    print(f"Saved {out_path} ({out_path.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
