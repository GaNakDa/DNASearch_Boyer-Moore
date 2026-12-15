"""Generate publication-quality Boyer-Moore SVG figures from archived benchmark CSVs.

Standard library only (no matplotlib required). Reads:
- results/team_20261104/summary.csv (shared team timings, comparisons, peak Python memory)
- results/individual_20261103/boyer_moore_results.csv (deterministic alignment & shift telemetry)

Writes 4 SVG charts to figures/boyer_moore/.
"""

from __future__ import annotations

import csv
from collections import defaultdict
from html import escape
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
TEAM_CSV = ROOT / "results" / "team_20261104" / "summary.csv"
INDIV_CSV = ROOT / "results" / "individual_20261103" / "boyer_moore_results.csv"
OUT_DIR = ROOT / "figures" / "boyer_moore"

# Consistent visual theme matching the Group D1 presentation slides
COLORS = {
    "title": "#143A35",
    "subtitle": "#4B5563",
    "axis": "#374151",
    "grid": "#E5E7EB",
    "bg": "#FFFFFF",
    "panel_bg": "#FAFBF9",
    "bm": "#C97A1B",          # Boyer-Moore amber/ochre (Random / primary)
    "bm_ecoli": "#0F766E",    # Teal (E. coli)
    "kmp": "#1D6F8A",         # KMP ocean blue
    "naive": "#6B7280",       # Naive slate gray
    "accent_red": "#B91C1C",  # Alert / highlight
    "callout_bg": "#FEF3C7",
    "callout_border": "#D97706",
}

FONT = "Segoe UI, -apple-system, BlinkMacSystemFont, Helvetica Neue, Arial, sans-serif"


def load_data():
    with TEAM_CSV.open(encoding="utf-8-sig") as f:
        team_rows = list(csv.DictReader(f))
    with INDIV_CSV.open(encoding="utf-8-sig") as f:
        indiv_rows = list(csv.DictReader(f))
    indiv_map = {
        (r["experiment"], r["text_file"], r["pattern_file"]): r for r in indiv_rows
    }
    return team_rows, indiv_map


def svg_header(w: int, h: int, title: str, subtitle: str) -> list[str]:
    return [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" role="img" aria-label="{escape(title)}">',
        f'  <rect width="{w}" height="{h}" fill="{COLORS["bg"]}" rx="10"/>',
        f'  <rect x="1" y="1" width="{w-2}" height="{h-2}" fill="none" stroke="#E5E7EB" stroke-width="1" rx="10"/>',
        f'  <text x="36" y="40" font-family="{FONT}" font-size="21" font-weight="700" fill="{COLORS["title"]}">{escape(title)}</text>',
        f'  <text x="36" y="62" font-family="{FONT}" font-size="13" fill="{COLORS["subtitle"]}">{escape(subtitle)}</text>',
    ]


def draw_grid_and_axes(
    el: list[str],
    x0: float,
    y0: float,
    pw: float,
    ph: float,
    y_min: float,
    y_max: float,
    y_ticks: list[float],
    y_fmt,
    y_label: str,
    x_label: str,
    panel_title: str,
) -> None:
    el.append(f'  <text x="{x0 + pw/2:.1f}" y="{y0 - 14:.1f}" text-anchor="middle" font-family="{FONT}" font-size="14" font-weight="700" fill="{COLORS["title"]}">{escape(panel_title)}</text>')
    el.append(f'  <rect x="{x0:.1f}" y="{y0:.1f}" width="{pw:.1f}" height="{ph:.1f}" fill="{COLORS["panel_bg"]}" stroke="#E5E7EB" stroke-width="1"/>')
    for tick in y_ticks:
        frac = (tick - y_min) / (y_max - y_min)
        ty = y0 + ph - frac * ph
        el.append(f'  <line x1="{x0:.1f}" y1="{ty:.1f}" x2="{x0 + pw:.1f}" y2="{ty:.1f}" stroke="{COLORS["grid"]}" stroke-width="1"/>')
        el.append(f'  <text x="{x0 - 10:.1f}" y="{ty + 4:.1f}" text-anchor="end" font-family="{FONT}" font-size="11.5" fill="{COLORS["axis"]}">{escape(y_fmt(tick))}</text>')
    # Bottom and left axes
    el.append(f'  <line x1="{x0:.1f}" y1="{y0 + ph:.1f}" x2="{x0 + pw:.1f}" y2="{y0 + ph:.1f}" stroke="#9CA3AF" stroke-width="1.2"/>')
    el.append(f'  <line x1="{x0:.1f}" y1="{y0:.1f}" x2="{x0:.1f}" y2="{y0 + ph:.1f}" stroke="#9CA3AF" stroke-width="1.2"/>')
    # Axis titles
    el.append(f'  <text x="{x0 + pw/2:.1f}" y="{y0 + ph + 44:.1f}" text-anchor="middle" font-family="{FONT}" font-size="12.5" font-weight="600" fill="{COLORS["axis"]}">{escape(x_label)}</text>')
    el.append(f'  <text transform="translate({x0 - 50:.1f},{y0 + ph/2:.1f}) rotate(-90)" text-anchor="middle" font-family="{FONT}" font-size="12.5" font-weight="600" fill="{COLORS["axis"]}">{escape(y_label)}</text>')


def build_exp1_svg(team_rows, indiv_map) -> str:
    """Exp 1: DNA Length Scaling (Runtime + Shift Efficiency)."""
    W, H = 980, 440
    el = svg_header(
        W, H,
        "Experiment 1: Boyer-Moore Scaling Across DNA Length (m = 32)",
        "Team Nov 4 benchmark (5 runs x 3 patterns per length) paired with deterministic alignment shift telemetry",
    )

    g = defaultdict(list)
    for r in team_rows:
        if r["experiment"] == "1":
            g[(r["source"], int(r["n"]), r["algorithm"])].append(r)

    ns = [100_000, 500_000, 1_000_000, 2_000_000, 4_000_000]
    series = {}
    for src in ("random", "ecoli"):
        for alg in ("Boyer-Moore", "Naive"):
            pts = []
            for n in ns:
                rs = g[(src, n, alg)]
                ms = sum(float(x["mean_ms"]) for x in rs) / len(rs)
                pts.append((n / 1e6, ms))
            series[(src, alg)] = pts

        shifts = []
        for n in ns:
            rs = g[(src, n, "Boyer-Moore")]
            sh = sum(float(indiv_map[("1", x["text_file"], x["pattern_file"])]["mean_shift"]) for x in rs) / len(rs)
            shifts.append((n / 1e6, sh))
        series[(src, "shift")] = shifts

    # Left panel: Runtime vs DNA length
    x0, y0, pw, ph = 82, 108, 390, 240
    draw_grid_and_axes(
        el, x0, y0, pw, ph,
        0, 200, [0, 50, 100, 150, 200],
        lambda v: f"{int(v)}",
        "Mean runtime (ms)", "DNA length (million bases)",
        "Mean Runtime vs. Naive Baseline",
    )

    def lx(val_m): return x0 + (val_m / 4.2) * pw
    def ly(ms): return y0 + ph - (ms / 200.0) * ph

    for tick in [0, 1, 2, 3, 4]:
        tx = lx(tick)
        el.append(f'  <text x="{tx:.1f}" y="{y0 + ph + 20:.1f}" text-anchor="middle" font-family="{FONT}" font-size="11.5" fill="{COLORS["axis"]}">{tick}M</text>')

    # Plot Naive dashed baselines
    for src, dash in [("random", "6,4"), ("ecoli", "3,3")]:
        pts = series[(src, "Naive")]
        path = " ".join(f"{'M' if i==0 else 'L'}{lx(x):.1f},{ly(y):.1f}" for i, (x, y) in enumerate(pts))
        el.append(f'  <path d="{path}" fill="none" stroke="{COLORS["naive"]}" stroke-width="1.8" stroke-dasharray="{dash}" opacity="0.8"/>')

    # Plot Boyer-Moore solid lines
    for src, col, dy_lbl in [("random", COLORS["bm"], -10), ("ecoli", COLORS["bm_ecoli"], 16)]:
        pts = series[(src, "Boyer-Moore")]
        path = " ".join(f"{'M' if i==0 else 'L'}{lx(x):.1f},{ly(y):.1f}" for i, (x, y) in enumerate(pts))
        el.append(f'  <path d="{path}" fill="none" stroke="{col}" stroke-width="2.8"/>')
        for x, y in pts:
            el.append(f'  <circle cx="{lx(x):.1f}" cy="{ly(y):.1f}" r="4.2" fill="{col}" stroke="#FFFFFF" stroke-width="1.2"/>')
        ex, ey = pts[-1]
        nv_end = series[(src, "Naive")][-1][1]
        ratio = nv_end / ey
        lbl = f"{ey:.1f} ms ({ratio:.2f}x faster)"
        el.append(f'  <text x="{lx(ex) - 6:.1f}" y="{ly(ey) + dy_lbl:.1f}" text-anchor="end" font-family="{FONT}" font-size="11.5" font-weight="700" fill="{col}">{lbl}</text>')

    # Naive label at 4M
    el.append(f'  <text x="{lx(4.0) - 6:.1f}" y="{ly(189.65) - 8:.1f}" text-anchor="end" font-family="{FONT}" font-size="11" fill="{COLORS["naive"]}">Naive: 187.2-189.6 ms</text>')

    # Right panel: Mean shift distance per alignment
    rx0, ry0, rpw, rph = 555, 108, 390, 240
    draw_grid_and_axes(
        el, rx0, ry0, rpw, rph,
        0, 10, [0, 2, 4, 6, 8, 10],
        lambda v: f"{int(v)}",
        "Mean shift (bases / alignment)", "DNA length (million bases)",
        "Shift Distance Stays Invariant Across DNA Length",
    )

    def rx(val_m): return rx0 + (val_m / 4.2) * rpw
    def ry(sh): return ry0 + rph - (sh / 10.0) * rph

    for tick in [0, 1, 2, 3, 4]:
        tx = rx(tick)
        el.append(f'  <text x="{tx:.1f}" y="{ry0 + rph + 20:.1f}" text-anchor="middle" font-family="{FONT}" font-size="11.5" fill="{COLORS["axis"]}">{tick}M</text>')

    for src, col, dy_lbl in [("ecoli", COLORS["bm_ecoli"], -10), ("random", COLORS["bm"], 17)]:
        pts = series[(src, "shift")]
        path = " ".join(f"{'M' if i==0 else 'L'}{rx(x):.1f},{ry(y):.1f}" for i, (x, y) in enumerate(pts))
        el.append(f'  <path d="{path}" fill="none" stroke="{col}" stroke-width="2.8"/>')
        for i, (x, y) in enumerate(pts):
            el.append(f'  <circle cx="{rx(x):.1f}" cy="{ry(y):.1f}" r="4.2" fill="{col}" stroke="#FFFFFF" stroke-width="1.2"/>')
            if i in (0, 2, 4):
                el.append(f'  <text x="{rx(x):.1f}" y="{ry(y) + dy_lbl:.1f}" text-anchor="middle" font-family="{FONT}" font-size="11" font-weight="600" fill="{col}">{y:.2f}</text>')

    # Shared Legend at bottom
    ly_leg = 414
    legend_items = [
        (170, COLORS["bm"], False, "Boyer-Moore (Random DNA)"),
        (395, COLORS["bm_ecoli"], False, "Boyer-Moore (E. coli DNA)"),
        (615, COLORS["naive"], True, "Naive baseline (Random / E. coli)"),
    ]
    for lx_i, col, dashed, text in legend_items:
        dash_attr = ' stroke-dasharray="5,3"' if dashed else ""
        el.append(f'  <line x1="{lx_i}" y1="{ly_leg}" x2="{lx_i+24}" y2="{ly_leg}" stroke="{col}" stroke-width="2.8"{dash_attr}/>')
        el.append(f'  <text x="{lx_i+30}" y="{ly_leg+4}" font-family="{FONT}" font-size="12" fill="{COLORS["axis"]}">{escape(text)}</text>')

    el.append("</svg>")
    return "\n".join(el)


def build_exp2_svg(team_rows, indiv_map) -> str:
    """Exp 2: Pattern Length -> Mean Shift & Sublinear Comparisons/Base."""
    W, H = 980, 445
    el = svg_header(
        W, H,
        "Experiment 2: Sublinear Search Efficiency vs. Pattern Length (n = 1,000,000)",
        "Longer patterns enable larger jumps, driving comparisons below 0.11 per DNA base (non-monotonic dips reflect 4-letter alphabet structure)",
    )

    g = defaultdict(list)
    for r in team_rows:
        if r["experiment"] == "2" and r["algorithm"] == "Boyer-Moore":
            g[(r["source"], int(r["m"]))].append(r)

    ms = [4, 8, 16, 32, 64, 128, 256, 512, 1000]
    data = {}
    for src in ("random", "ecoli"):
        shifts, cpbs = [], []
        for m in ms:
            rs = g[(src, m)]
            sh = sum(float(indiv_map[("2", x["text_file"], x["pattern_file"])]["mean_shift"]) for x in rs) / len(rs)
            sc = sum(float(x["search_comparisons"]) for x in rs) / len(rs)
            shifts.append(sh)
            cpbs.append(sc / 1_000_000.0)
        data[src] = (shifts, cpbs)

    # Left panel: Mean shift vs pattern length
    x0, y0, pw, ph = 82, 108, 390, 240
    draw_grid_and_axes(
        el, x0, y0, pw, ph,
        0, 16, [0, 4, 8, 12, 16],
        lambda v: f"{int(v)}",
        "Mean shift (bases / alignment)", "Pattern length m (bases, categorical log scale)",
        "Mean Alignment Shift Grows with Pattern Length",
    )

    def px(idx, ox, width):
        return ox + 22 + idx * ((width - 44) / (len(ms) - 1))

    for i, m in enumerate(ms):
        tx = px(i, x0, pw)
        el.append(f'  <text x="{tx:.1f}" y="{y0 + ph + 20:.1f}" text-anchor="middle" font-family="{FONT}" font-size="11" fill="{COLORS["axis"]}">{m}</text>')

    def ly_sh(v): return y0 + ph - (v / 16.0) * ph

    for src, col, lbl_pos in [("random", COLORS["bm"], {0: -10, 3: 16, 8: -10}), ("ecoli", COLORS["bm_ecoli"], {0: 16, 3: -10, 6: -10, 8: 16})]:
        vals = data[src][0]
        path = " ".join(f"{'M' if i==0 else 'L'}{px(i,x0,pw):.1f},{ly_sh(v):.1f}" for i, v in enumerate(vals))
        el.append(f'  <path d="{path}" fill="none" stroke="{col}" stroke-width="2.8"/>')
        for i, v in enumerate(vals):
            cx, cy = px(i, x0, pw), ly_sh(v)
            el.append(f'  <circle cx="{cx:.1f}" cy="{cy:.1f}" r="4.0" fill="{col}" stroke="#FFFFFF" stroke-width="1.2"/>')
            if i in lbl_pos:
                el.append(f'  <text x="{cx:.1f}" y="{cy + lbl_pos[i]:.1f}" text-anchor="middle" font-family="{FONT}" font-size="11" font-weight="700" fill="{col}">{v:.2f}</text>')

    # Right panel: Search comparisons per DNA base
    rx0, ry0, rpw, rph = 555, 108, 390, 240
    draw_grid_and_axes(
        el, rx0, ry0, rpw, rph,
        0, 1.4, [0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4],
        lambda v: f"{v:.1f}",
        "Search comparisons / text base", "Pattern length m (bases, categorical log scale)",
        "Comparisons per Text Base (Sublinear < 1.0)",
    )

    for i, m in enumerate(ms):
        tx = px(i, rx0, rpw)
        el.append(f'  <text x="{tx:.1f}" y="{ry0 + rph + 20:.1f}" text-anchor="middle" font-family="{FONT}" font-size="11" fill="{COLORS["axis"]}">{m}</text>')

    def ry_cpb(v): return ry0 + rph - (v / 1.4) * rph

    # Reference lines for Naive (~1.333) and KMP (~1.248) and Linear 1.0
    for ref_val, ref_col, ref_lbl, dy in [
        (1.333, COLORS["naive"], "Naive (~1.33/base)", -6),
        (1.248, COLORS["kmp"], "KMP (~1.25/base)", 13),
        (1.000, "#9CA3AF", "1.0 linear barrier", -5),
    ]:
        ry_line = ry_cpb(ref_val)
        el.append(f'  <line x1="{rx0:.1f}" y1="{ry_line:.1f}" x2="{rx0+rpw:.1f}" y2="{ry_line:.1f}" stroke="{ref_col}" stroke-width="1.4" stroke-dasharray="5,4"/>')
        el.append(f'  <text x="{rx0+rpw-6:.1f}" y="{ry_line + dy:.1f}" text-anchor="end" font-family="{FONT}" font-size="10.5" font-weight="600" fill="{ref_col}">{ref_lbl}</text>')

    for src, col, lbl_pos in [("random", COLORS["bm"], {0: 16, 3: 16, 8: 16}), ("ecoli", COLORS["bm_ecoli"], {0: -9, 3: -9, 8: -9})]:
        vals = data[src][1]
        path = " ".join(f"{'M' if i==0 else 'L'}{px(i,rx0,rpw):.1f},{ry_cpb(v):.1f}" for i, v in enumerate(vals))
        el.append(f'  <path d="{path}" fill="none" stroke="{col}" stroke-width="2.8"/>')
        for i, v in enumerate(vals):
            cx, cy = px(i, rx0, rpw), ry_cpb(v)
            el.append(f'  <circle cx="{cx:.1f}" cy="{cy:.1f}" r="4.0" fill="{col}" stroke="#FFFFFF" stroke-width="1.2"/>')
            if i in lbl_pos:
                el.append(f'  <text x="{cx:.1f}" y="{cy + lbl_pos[i]:.1f}" text-anchor="middle" font-family="{FONT}" font-size="10.8" font-weight="700" fill="{col}">{v:.3f}</text>')

    # Legend
    ly_leg = 418
    for lx_i, col, text in [
        (240, COLORS["bm"], "Boyer-Moore (Random DNA)"),
        (480, COLORS["bm_ecoli"], "Boyer-Moore (E. coli DNA)"),
    ]:
        el.append(f'  <line x1="{lx_i}" y1="{ly_leg}" x2="{lx_i+24}" y2="{ly_leg}" stroke="{col}" stroke-width="2.8"/>')
        el.append(f'  <text x="{lx_i+30}" y="{ly_leg+4}" font-family="{FONT}" font-size="12" fill="{COLORS["axis"]}">{escape(text)}</text>')

    el.append("</svg>")
    return "\n".join(el)


def build_exp3_svg(team_rows, indiv_map) -> str:
    """Exp 3: Repetitive DNA across A, AC, ACGT (n = 70,000, m = 32)."""
    W, H = 980, 460
    el = svg_header(
        W, H,
        "Experiment 3: Repetitive DNA — Period Scaling & Alignment Overhead (n = 70,000, m = 32)",
        "Without the Galil rule, repeated full matches scale as m * (n - m + 1) / p; end- vs. start-mismatch exposes 32x alignment overhead",
    )

    exp3 = {}
    for r in team_rows:
        if r["experiment"] == "3" and r["n"] == "70000":
            exp3[(r["repeat_unit"], r["condition"], r["algorithm"])] = r

    # Left panel: Repeated full matches runtime across A (p=1), AC (p=2), ACGT (p=4)
    x0, y0, pw, ph = 82, 112, 390, 240
    draw_grid_and_axes(
        el, x0, y0, pw, ph,
        0, 70, [0, 10, 20, 30, 40, 50, 60, 70],
        lambda v: f"{int(v)}",
        "Mean runtime (ms)", "Repeat unit & pattern period p = shift[0]",
        "Repeated Full Matches: Boyer-Moore vs. KMP",
    )

    units = [("A", "A (p=1)"), ("AC", "AC (p=2)"), ("ACGT", "ACGT (p=4)")]
    bw = 38
    group_centers = [x0 + 75, x0 + 195, x0 + 315]
    for (unit, ulbl), cx in zip(units, group_centers):
        bm_ms = float(exp3[(unit, "many_matches", "Boyer-Moore")]["mean_ms"])
        kmp_ms = float(exp3[(unit, "many_matches", "KMP")]["mean_ms"])
        bm_sc = int(exp3[(unit, "many_matches", "Boyer-Moore")]["search_comparisons"])

        # BM bar
        bh = (bm_ms / 70.0) * ph
        bx = cx - bw - 4
        by = y0 + ph - bh
        el.append(f'  <rect x="{bx:.1f}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="{COLORS["bm"]}" rx="3"/>')
        el.append(f'  <text x="{bx + bw/2:.1f}" y="{by - 6:.1f}" text-anchor="middle" font-family="{FONT}" font-size="11" font-weight="700" fill="{COLORS["bm"]}">{bm_ms:.1f}</text>')
        # Comparison count inside/above
        el.append(f'  <text x="{bx + bw/2:.1f}" y="{by - 19:.1f}" text-anchor="middle" font-family="{FONT}" font-size="9.5" fill="{COLORS["subtitle"]}">({bm_sc/1e6:.2f}M cmp)</text>')

        # KMP bar
        kh = (kmp_ms / 70.0) * ph
        kx = cx + 4
        ky = y0 + ph - kh
        el.append(f'  <rect x="{kx:.1f}" y="{ky:.1f}" width="{bw}" height="{kh:.1f}" fill="{COLORS["kmp"]}" rx="3"/>')
        el.append(f'  <text x="{kx + bw/2:.1f}" y="{ky - 6:.1f}" text-anchor="middle" font-family="{FONT}" font-size="11" font-weight="700" fill="{COLORS["kmp"]}">{kmp_ms:.2f}</text>')

        el.append(f'  <text x="{cx:.1f}" y="{y0 + ph + 20:.1f}" text-anchor="middle" font-family="{FONT}" font-size="12" font-weight="600" fill="{COLORS["axis"]}">{ulbl}</text>')

    # Right panel: A-only mismatch position paradox (End vs Start mismatch)
    rx0, ry0, rpw, rph = 555, 112, 390, 240
    draw_grid_and_axes(
        el, rx0, ry0, rpw, rph,
        0, 8, [0, 2, 4, 6, 8],
        lambda v: f"{int(v)}",
        "Boyer-Moore runtime (ms)", "Mismatch condition on 70,000 repeated A's",
        "Comparison Count != Runtime (Both ~70k Comparisons)",
    )

    m_cases = [
        ("end_mismatch", "End mismatch", "A*31 + mismatch"),
        ("start_mismatch", "Start mismatch", "mismatch + A*31"),
    ]
    rcenters = [rx0 + 110, rx0 + 280]
    rbw = 78
    for (cond, title_c, sub_c), cx in zip(m_cases, rcenters):
        row = exp3[("A", cond, "Boyer-Moore")]
        ir = indiv_map[("3", row["text_file"], row["pattern_file"])]
        ms_val = float(row["mean_ms"])
        sc_val = int(row["search_comparisons"])
        aln_val = int(ir["alignments"])
        sh_val = float(ir["mean_shift"])

        bh = (ms_val / 8.0) * rph
        bx = cx - rbw / 2
        by = ry0 + rph - bh
        col = COLORS["bm"] if cond == "end_mismatch" else COLORS["bm_ecoli"]
        el.append(f'  <rect x="{bx:.1f}" y="{by:.1f}" width="{rbw}" height="{bh:.1f}" fill="{col}" rx="4"/>')
        el.append(f'  <text x="{cx:.1f}" y="{by - 8:.1f}" text-anchor="middle" font-family="{FONT}" font-size="13" font-weight="700" fill="{col}">{ms_val:.3f} ms</text>')
        # Annotation box above start_mismatch or inside
        detail_y = by - 25 if cond == "start_mismatch" else by + 22
        txt_col = COLORS["axis"] if cond == "start_mismatch" else "#FFFFFF"
        el.append(f'  <text x="{cx:.1f}" y="{detail_y:.1f}" text-anchor="middle" font-family="{FONT}" font-size="10.5" font-weight="600" fill="{txt_col}">{sc_val:,} cmp</text>')
        el.append(f'  <text x="{cx:.1f}" y="{detail_y + 14:.1f}" text-anchor="middle" font-family="{FONT}" font-size="10.5" fill="{txt_col}">{aln_val:,} aligns</text>')
        el.append(f'  <text x="{cx:.1f}" y="{detail_y + 28:.1f}" text-anchor="middle" font-family="{FONT}" font-size="10.5" fill="{txt_col}">shift = {sh_val:.0f}</text>')

        el.append(f'  <text x="{cx:.1f}" y="{ry0 + rph + 18:.1f}" text-anchor="middle" font-family="{FONT}" font-size="12" font-weight="600" fill="{COLORS["axis"]}">{title_c}</text>')
        el.append(f'  <text x="{cx:.1f}" y="{ry0 + rph + 33:.1f}" text-anchor="middle" font-family="{FONT}" font-size="10.5" fill="{COLORS["subtitle"]}">({sub_c})</text>')

    # Callout annotation on right panel
    el.append(f'  <rect x="{rx0 + 188:.1f}" y="{ry0 + 14:.1f}" width="188" height="44" fill="{COLORS["callout_bg"]}" stroke="{COLORS["callout_border"]}" stroke-width="1" rx="6"/>')
    el.append(f'  <text x="{rx0 + 282:.1f}" y="{ry0 + 32:.1f}" text-anchor="middle" font-family="{FONT}" font-size="11" font-weight="700" fill="#92400E">3.24x slower despite ~equal cmp</text>')
    el.append(f'  <text x="{rx0 + 282:.1f}" y="{ry0 + 48:.1f}" text-anchor="middle" font-family="{FONT}" font-size="10.5" fill="#92400E">32x more alignments &amp; shift lookups</text>')

    # Bottom Legend
    ly_leg = 432
    for lx_i, col, text in [
        (185, COLORS["bm"], "Boyer-Moore (no Galil rule)"),
        (430, COLORS["kmp"], "KMP (linear O(n+m))"),
        (640, COLORS["bm_ecoli"], "Boyer-Moore (32-base jump)"),
    ]:
        el.append(f'  <rect x="{lx_i}" y="{ly_leg - 10}" width="14" height="12" fill="{col}" rx="2"/>')
        el.append(f'  <text x="{lx_i + 20}" y="{ly_leg}" font-family="{FONT}" font-size="12" fill="{COLORS["axis"]}">{escape(text)}</text>')

    el.append("</svg>")
    return "\n".join(el)


def build_memory_tradeoff_svg(team_rows) -> str:
    """Memory vs Speedup Trade-off across pattern lengths (Random DNA, n = 1,000,000)."""
    W, H = 980, 445
    el = svg_header(
        W, H,
        "Space-Time Trade-off: Peak Traced Python Memory vs. Speedup (Random DNA, n = 1,000,000)",
        "Boyer-Moore invests extra preprocessing memory (up to 47.80 KiB at m = 1,000) to achieve up to 5.06x speedup over Naive",
    )

    g = defaultdict(list)
    for r in team_rows:
        if r["experiment"] == "2" and r["source"] == "random":
            g[(int(r["m"]), r["algorithm"])].append(r)

    ms_mem = [8, 16, 32, 64, 128, 256, 512, 1000]
    ms_all = [4, 8, 16, 32, 64, 128, 256, 512, 1000]

    # Left panel: Peak Python memory (m=8..1000)
    x0, y0, pw, ph = 82, 108, 390, 240
    draw_grid_and_axes(
        el, x0, y0, pw, ph,
        0, 55, [0, 10, 20, 30, 40, 50],
        lambda v: f"{int(v)}",
        "Peak traced allocation (KiB)", "Pattern length m (m = 4 omitted: ~154 KiB output-dominated)",
        "Preprocessing Memory Growth (CPython tracemalloc)",
    )

    def px(idx, count, ox, width):
        return ox + 22 + idx * ((width - 44) / (count - 1))

    def ly_mem(v): return y0 + ph - (v / 55.0) * ph

    for i, m in enumerate(ms_mem):
        tx = px(i, len(ms_mem), x0, pw)
        el.append(f'  <text x="{tx:.1f}" y="{y0 + ph + 20:.1f}" text-anchor="middle" font-family="{FONT}" font-size="11" fill="{COLORS["axis"]}">{m}</text>')

    for alg, col in [("Naive", COLORS["naive"]), ("KMP", COLORS["kmp"]), ("Boyer-Moore", COLORS["bm"])]:
        vals = [sum(float(r["peak_python_bytes"]) for r in g[(m, alg)]) / len(g[(m, alg)]) / 1024.0 for m in ms_mem]
        path = " ".join(f"{'M' if i==0 else 'L'}{px(i,len(ms_mem),x0,pw):.1f},{ly_mem(v):.1f}" for i, v in enumerate(vals))
        el.append(f'  <path d="{path}" fill="none" stroke="{col}" stroke-width="2.6"/>')
        for i, v in enumerate(vals):
            cx, cy = px(i, len(ms_mem), x0, pw), ly_mem(v)
            el.append(f'  <circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.8" fill="{col}" stroke="#FFFFFF" stroke-width="1.1"/>')
        end_x, end_y = px(len(ms_mem) - 1, len(ms_mem), x0, pw), ly_mem(vals[-1])
        dy = -9 if alg == "Boyer-Moore" else (-8 if alg == "KMP" else -6)
        el.append(f'  <text x="{end_x - 4:.1f}" y="{end_y + dy:.1f}" text-anchor="end" font-family="{FONT}" font-size="11" font-weight="700" fill="{col}">{vals[-1]:.2f} KiB</text>')

    # Callout for CPython int cache (>256)
    cx_256 = px(5, len(ms_mem), x0, pw)
    el.append(f'  <line x1="{cx_256:.1f}" y1="{y0 + 18:.1f}" x2="{cx_256:.1f}" y2="{y0 + ph:.1f}" stroke="{COLORS["callout_border"]}" stroke-width="1.2" stroke-dasharray="4,3"/>')
    el.append(f'  <rect x="{x0 + 14:.1f}" y="{y0 + 14:.1f}" width="218" height="40" fill="{COLORS["callout_bg"]}" stroke="{COLORS["callout_border"]}" stroke-width="1" rx="6"/>')
    el.append(f'  <text x="{x0 + 123:.1f}" y="{y0 + 30:.1f}" text-anchor="middle" font-family="{FONT}" font-size="10.5" font-weight="700" fill="#92400E">CPython int cache boundary (m &gt; 256)</text>')
    el.append(f'  <text x="{x0 + 123:.1f}" y="{y0 + 45:.1f}" text-anchor="middle" font-family="{FONT}" font-size="10" fill="#92400E">shift/border ints allocate 28 B objects</text>')

    # Right panel: Speedup over Naive across m=4..1000
    rx0, ry0, rpw, rph = 555, 108, 390, 240
    draw_grid_and_axes(
        el, rx0, ry0, rpw, rph,
        0, 6, [0, 1, 2, 3, 4, 5, 6],
        lambda v: f"{int(v)}x",
        "Speedup vs. Naive (Naive ms / Alg ms)", "Pattern length m (bases)",
        "Runtime Speedup Over Naive Baseline",
    )

    def ry_sp(v): return ry0 + rph - (v / 6.0) * rph

    # 1x baseline
    el.append(f'  <line x1="{rx0:.1f}" y1="{ry_sp(1.0):.1f}" x2="{rx0+rpw:.1f}" y2="{ry_sp(1.0):.1f}" stroke="{COLORS["naive"]}" stroke-width="1.3" stroke-dasharray="5,4"/>')

    for i, m in enumerate(ms_all):
        tx = px(i, len(ms_all), rx0, rpw)
        el.append(f'  <text x="{tx:.1f}" y="{ry0 + rph + 20:.1f}" text-anchor="middle" font-family="{FONT}" font-size="11" fill="{COLORS["axis"]}">{m}</text>')

    for alg, col in [("KMP", COLORS["kmp"]), ("Boyer-Moore", COLORS["bm"])]:
        vals = []
        for m in ms_all:
            nv = sum(float(r["mean_ms"]) for r in g[(m, "Naive")]) / len(g[(m, "Naive")])
            av = sum(float(r["mean_ms"]) for r in g[(m, alg)]) / len(g[(m, alg)])
            vals.append(nv / av)
        path = " ".join(f"{'M' if i==0 else 'L'}{px(i,len(ms_all),rx0,rpw):.1f},{ry_sp(v):.1f}" for i, v in enumerate(vals))
        el.append(f'  <path d="{path}" fill="none" stroke="{col}" stroke-width="2.8"/>')
        for i, v in enumerate(vals):
            cx, cy = px(i, len(ms_all), rx0, rpw), ry_sp(v)
            el.append(f'  <circle cx="{cx:.1f}" cy="{cy:.1f}" r="4.0" fill="{col}" stroke="#FFFFFF" stroke-width="1.2"/>')
            if alg == "Boyer-Moore" and i in (0, 3, 6, 8):
                el.append(f'  <text x="{cx:.1f}" y="{cy - 10:.1f}" text-anchor="middle" font-family="{FONT}" font-size="11" font-weight="700" fill="{col}">{v:.2f}x</text>')
            elif alg == "KMP" and i == 8:
                el.append(f'  <text x="{cx - 4:.1f}" y="{cy - 10:.1f}" text-anchor="end" font-family="{FONT}" font-size="11" font-weight="700" fill="{col}">KMP {v:.2f}x</text>')

    # Legend
    ly_leg = 418
    for lx_i, col, text in [
        (215, COLORS["bm"], "Boyer-Moore"),
        (395, COLORS["kmp"], "KMP"),
        (535, COLORS["naive"], "Naive (1.0x baseline)"),
    ]:
        el.append(f'  <line x1="{lx_i}" y1="{ly_leg}" x2="{lx_i+24}" y2="{ly_leg}" stroke="{col}" stroke-width="2.8"/>')
        el.append(f'  <text x="{lx_i+30}" y="{ly_leg+4}" font-family="{FONT}" font-size="12" fill="{COLORS["axis"]}">{escape(text)}</text>')

    el.append("</svg>")
    return "\n".join(el)


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    team_rows, indiv_map = load_data()

    outputs = {
        "bm_exp1_dna_scaling.svg": build_exp1_svg(team_rows, indiv_map),
        "bm_exp2_sublinear_shift.svg": build_exp2_svg(team_rows, indiv_map),
        "bm_exp3_repetitive_periods.svg": build_exp3_svg(team_rows, indiv_map),
        "bm_memory_tradeoff.svg": build_memory_tradeoff_svg(team_rows),
    }
    for name, content in outputs.items():
        path = OUT_DIR / name
        path.write_text(content, encoding="utf-8")
        print(f"Wrote {path.relative_to(ROOT)} ({len(content):,} bytes)")


if __name__ == "__main__":
    main()
