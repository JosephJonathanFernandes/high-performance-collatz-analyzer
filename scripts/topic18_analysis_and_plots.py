#!/usr/bin/env python3
"""
Topic 18 Analysis & SVG Plotter (Python 3.12 stdlib only):
  Pillar 1: Exact Reverse-Tree Multifractal Free Energy psi(t), Derrida-Spohn Freezing Transition t_c & Extremal gamma*
  Pillar 2: Collatz Tree Lowest Common Ancestor (LCA) Funnel Spectrum & Birthday-Collision Zipf Tail (beta = 1)
  Pillar 3: Generalized 3n+d Multi-Cycle Basin Attractors & Bulk Cumulant Universality (d in {1,5,7,11,13,17,19})

Reads:  data/topic18_multifractal_lca_3n_plus_d_raw.csv
Writes: data/multifractal_lca_3n_plus_d.svg
"""

import csv
import math
import xml.etree.ElementTree as ET

RAW_CSV = "data/topic18_multifractal_lca_3n_plus_d_raw.csv"
OUT_SVG = "data/multifractal_lca_3n_plus_d.svg"

LN2 = math.log(2.0)
LN3 = math.log(3.0)
DRIFT_THEORY = math.log(3.0 / 4.0)
KAPPA1_THEORY = 1.0 / abs(DRIFT_THEORY)
KAPPA2_THEORY = (2.0 * LN2 * LN2) / (abs(DRIFT_THEORY) ** 3)

T_GRID = [-2.0 + 0.2 * j for j in range(17)]
LCA_THRESHOLDS = [
    10, 30, 100, 300,
    1000, 3000, 10000, 30000,
    100000, 300000, 1000000, 3000000,
    10000000, 30000000, 100000000, 1000000000,
]
FUNNEL_NODES = [1, 5, 13, 17, 11, 61, 325, 433, 577, 911, 23, 35, 53, 7]


def xml_escape(s: str) -> str:
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def psi_exact_matrix(t: float) -> float:
    """Exact log Perron-Frobenius eigenvalue ln(lambda_1(t)) of the compressed reverse-tree 2x2 transfer matrix."""
    a = (1.0 / 3.0) * ((2.0 / 3.0) ** t)
    b = (4.0 ** t) + (1.0 / 3.0) * ((4.0 / 3.0) ** t)
    lam = 0.5 * (a + math.sqrt(a * a + 4.0 * b))
    return math.log(lam)


def psi_lw_iid(t: float) -> float:
    """Lagarias-Weiss (1992) i.i.d. reverse branching process log-MGF: ln(2^t + (1/3)*(2/3)^t)."""
    return math.log((2.0 ** t) + (1.0 / 3.0) * ((2.0 / 3.0) ** t))


def solve_freezing_point(psi_fn):
    """
    Solve Derrida-Spohn / Biggins freezing saddle point t_c < 0 where psi(t_c) - t_c * psi'(t_c) = 0.
    Returns (t_c, alpha_min = psi'(t_c), gamma_star = 1 / alpha_min).
    """
    def dpsi(t: float) -> float:
        h = 1e-5
        return (-psi_fn(t + 2 * h) + 8 * psi_fn(t + h) - 8 * psi_fn(t - h) + psi_fn(t - 2 * h)) / (12 * h)

    def g(t: float) -> float:
        return psi_fn(t) - t * dpsi(t)

    # g(0) = psi(0) = ln(4/3) > 0; as t -> -inf, g(t) -> -inf
    lo, hi = -5.0, -0.01
    assert g(lo) < 0.0 and g(hi) > 0.0, (g(lo), g(hi))
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if g(mid) > 0.0:
            hi = mid
        else:
            lo = mid
    tc = 0.5 * (lo + hi)
    alpha_min = dpsi(tc)
    return tc, alpha_min, 1.0 / alpha_min


def exact_powerlaw_mle_bins(edges: list[int], counts: list[int]):
    """
    Exact multinomial/Poisson MLE for P(X > M) ~ C * M^(-beta) on disjoint bins [edges[i], edges[i+1]).
    Bin probability proportional to edges[i]^(-beta) - edges[i+1]^(-beta).
    Returns (beta_hat, ci_lo, ci_hi, lrt_beta1, p_beta1).
    """
    tot = sum(counts)
    if tot == 0:
        return float("nan"), float("nan"), float("nan"), float("nan"), float("nan")

    def loglik(beta: float) -> float:
        if beta <= 0.01:
            return -1e30
        ws = [(edges[i] ** (-beta)) - (edges[i + 1] ** (-beta)) for i in range(len(counts))]
        sw = sum(ws)
        if sw <= 0.0:
            return -1e30
        ll = 0.0
        for c, w in zip(counts, ws):
            if c > 0:
                ll += c * math.log(w / sw)
        return ll

    # Golden-section search on [0.2, 2.5]
    a, b = 0.2, 2.5
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    c1 = b - gr * (b - a)
    c2 = a + gr * (b - a)
    f1, f2 = loglik(c1), loglik(c2)
    for _ in range(80):
        if f1 < f2:
            a = c1
            c1 = c2
            f1 = f2
            c2 = a + gr * (b - a)
            f2 = loglik(c2)
        else:
            b = c2
            c2 = c1
            f2 = f1
            c1 = b - gr * (b - a)
            f1 = loglik(c1)
    bhat = 0.5 * (a + b)
    ll_max = loglik(bhat)
    target = ll_max - 1.9207294103470658  # 0.5 * chi2_{1, 0.95}

    # Bracket CI
    lo_a, lo_b = 0.05, bhat
    for _ in range(70):
        m = 0.5 * (lo_a + lo_b)
        if loglik(m) < target:
            lo_a = m
        else:
            lo_b = m
    ci_lo = 0.5 * (lo_a + lo_b)

    hi_a, hi_b = bhat, 3.0
    for _ in range(70):
        m = 0.5 * (hi_a + hi_b)
        if loglik(m) > target:
            hi_a = m
        else:
            hi_b = m
    ci_hi = 0.5 * (hi_a + hi_b)

    lrt = max(0.0, 2.0 * (ll_max - loglik(1.0)))
    pval = math.erfc(math.sqrt(lrt / 2.0))
    return bhat, ci_lo, ci_hi, lrt, pval


def parse_raw(path: str):
    mf_rows = []
    lca_summary = {}
    lca_tail = {}
    lca_funnel = {}
    shift_bulk = {}
    shift_cycles = {}

    with open(path, newline="") as f:
        for row in csv.reader(f):
            if not row:
                continue
            tag = row[0]
            if tag == "MF_TREE":
                mf_rows.append({
                    "d": int(row[1]),
                    "count": int(row[2]),
                    "min_n": int(row[3]),
                    "max_n": int(row[4]),
                    "lnZ": [float(x) for x in row[5:]],
                })
            elif tag == "LCA_SUMMARY":
                N = int(row[1])
                lca_summary[N] = {"pairs": int(row[2]), "mean_ln": float(row[3]), "max_lca": int(row[4])}
            elif tag == "LCA_TAIL":
                lca_tail[int(row[1])] = [int(x) for x in row[2:]]
            elif tag == "LCA_FUNNEL":
                lca_funnel[int(row[1])] = [int(x) for x in row[2:]]
            elif tag == "SHIFT_BULK":
                d = int(row[1])
                shift_bulk[d] = {
                    "trajs": int(row[2]),
                    "timeouts": int(row[3]),
                    "v_step": float(row[4]),
                    "mu_step": float(row[5]),
                    "kappa1": float(row[6]),
                    "kappa2": float(row[7]),
                }
            elif tag == "SHIFT_CYCLE":
                d = int(row[1])
                N = int(row[2])
                shift_cycles.setdefault((d, N), []).append((int(row[3]), int(row[4]), int(row[5]), int(row[6])))
    return mf_rows, lca_summary, lca_tail, lca_funnel, shift_bulk, shift_cycles


def build_svg(mf_emp_slopes, tc_mat, alpha_mat, lca_tail, lca_summary, beta_hat, c_lca, shift_bulk, shift_cycles):
    W, H = 1380, 470
    bg = "#0d1117"
    panel_bg = "#161b22"
    border = "#30363d"
    text_col = "#e6edf3"
    muted = "#8b949e"
    cyan = "#58a6ff"
    orange = "#f0883e"
    green = "#3fb950"
    purple = "#bc8cff"
    yellow = "#d29922"
    red = "#f85149"

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        f'<rect width="{W}" height="{H}" fill="{bg}"/>',
        f'<text x="{W/2:.1f}" y="28" fill="{text_col}" font-family="sans-serif" font-size="16" font-weight="bold" text-anchor="middle">'
        + xml_escape("Topic 18: Reverse-Tree Multifractal Freezing, Collatz LCA Zipf Law, and 3n+d Multi-Cycle Universality")
        + "</text>",
    ]

    pw, ph = 420, 385
    py = 48
    pxs = [25, 480, 935]
    for px in pxs:
        parts.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="8" fill="{panel_bg}" stroke="{border}" stroke-width="1"/>')

    # =========================================================================
    # Panel A: Reverse-Tree Multifractal Free Energy psi(t) & Freezing Transition
    # =========================================================================
    px = pxs[0]
    ox, oy, cw, ch = px + 58, py + 42, pw - 78, ph - 98
    parts.append(f'<text x="{px + pw/2:.1f}" y="{py + 22}" fill="{text_col}" font-family="sans-serif" font-size="12.5" font-weight="bold" text-anchor="middle">'
                 + xml_escape("A. Reverse-Tree Free Energy psi(t) &amp; Freezing") + "</text>")

    tmin, tmax = -2.05, 1.25
    pmin, pmax = -0.35, 1.15

    def sx_a(t): return ox + (t - tmin) / (tmax - tmin) * cw
    def sy_a(p): return oy + ch - (p - pmin) / (pmax - pmin) * ch

    for pv in [-0.2, 0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        yy = sy_a(pv)
        parts.append(f'<line x1="{ox:.1f}" y1="{yy:.1f}" x2="{ox+cw:.1f}" y2="{yy:.1f}" stroke="#21262d" stroke-width="1"/>')
        parts.append(f'<text x="{ox-6:.1f}" y="{yy+4:.1f}" fill="{muted}" font-family="monospace" font-size="10" text-anchor="end">{pv:.1f}</text>')
    for tv in [-2.0, -1.0, 0.0, 1.0]:
        xx = sx_a(tv)
        parts.append(f'<line x1="{xx:.1f}" y1="{oy:.1f}" x2="{xx:.1f}" y2="{oy+ch:.1f}" stroke="#21262d" stroke-width="1"/>')
        parts.append(f'<text x="{xx:.1f}" y="{oy+ch+15:.1f}" fill="{muted}" font-family="monospace" font-size="10" text-anchor="middle">{tv:+.1f}</text>')

    # Vertical dashed line at Derrida-Spohn t_c
    xtc = sx_a(tc_mat)
    parts.append(f'<line x1="{xtc:.1f}" y1="{oy:.1f}" x2="{xtc:.1f}" y2="{oy+ch:.1f}" stroke="{yellow}" stroke-width="1.3" stroke-dasharray="4,3"/>')
    parts.append(f'<text x="{xtc+4:.1f}" y="{oy+16:.1f}" fill="{yellow}" font-family="monospace" font-size="9.5">t_c={tc_mat:.2f}</text>')

    parts.append(f'<line x1="{ox}" y1="{oy}" x2="{ox}" y2="{oy+ch}" stroke="{muted}" stroke-width="1"/>')
    parts.append(f'<line x1="{ox}" y1="{oy+ch}" x2="{ox+cw}" y2="{oy+ch}" stroke="{muted}" stroke-width="1"/>')
    parts.append(f'<text x="{ox+cw/2:.1f}" y="{oy+ch+34:.1f}" fill="{muted}" font-family="sans-serif" font-size="11" text-anchor="middle">Inverse temperature t in Z_d(t) = sum n^t</text>')
    parts.append(f'<text x="{px+14}" y="{oy+ch/2:.1f}" fill="{muted}" font-family="sans-serif" font-size="11" text-anchor="middle" transform="rotate(-90 {px+14} {oy+ch/2:.1f})">Free energy psi(t) = d/dd ln Z_d(t)</text>')

    # Exact annealed psi_exact_matrix(t) curve (cyan) and frozen glassy line t * alpha_min for t <= t_c (red dashed)
    ann_pts = []
    for k in range(101):
        tv = -2.0 + 3.2 * (k / 100.0)
        pv = psi_exact_matrix(tv)
        if pmin <= pv <= pmax:
            ann_pts.append((sx_a(tv), sy_a(pv)))
    parts.append(f'<polyline fill="none" stroke="{cyan}" stroke-width="2" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in ann_pts) + '"/>')

    # Frozen branch for t in [-2.0, t_c]
    frz_pts = [(sx_a(-2.0), sy_a(-2.0 * alpha_mat)), (sx_a(tc_mat), sy_a(tc_mat * alpha_mat))]
    parts.append(f'<polyline fill="none" stroke="{red}" stroke-width="1.8" stroke-dasharray="5,3" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in frz_pts) + '"/>')

    # Exact empirical OLS slopes over d=40..60 (orange dots)
    for tv, emp_p in zip(T_GRID, mf_emp_slopes):
        if pmin <= emp_p <= pmax:
            parts.append(f'<circle cx="{sx_a(tv):.1f}" cy="{sy_a(emp_p):.1f}" r="3.1" fill="{orange}"/>')

    lx, ly = ox + 10, oy + ch - 66
    parts.append(f'<rect x="{lx}" y="{ly}" width="186" height="58" rx="4" fill="#0d1117" fill-opacity="0.88" stroke="{border}" stroke-width="1"/>')
    for idx, (col, lbl) in enumerate([
        (cyan, "Exact matrix ln lam_1(t)"),
        (red, "Glassy branch t*alpha_min"),
        (orange, "Exact tree d=40..60"),
    ]):
        yy = ly + 15 + idx * 17
        parts.append(f'<line x1="{lx+8}" y1="{yy-3}" x2="{lx+24}" y2="{yy-3}" stroke="{col}" stroke-width="2"/>')
        parts.append(f'<text x="{lx+30}" y="{yy}" fill="{text_col}" font-family="monospace" font-size="9.5">{xml_escape(lbl)}</text>')

    # =========================================================================
    # Panel B: Collatz Tree LCA Coalescence Zipf Tail P(LCA > M) ~ C * M^(-1)
    # =========================================================================
    px = pxs[1]
    ox, oy, cw, ch = px + 58, py + 42, pw - 78, ph - 98
    parts.append(f'<text x="{px + pw/2:.1f}" y="{py + 22}" fill="{text_col}" font-family="sans-serif" font-size="12.5" font-weight="bold" text-anchor="middle">'
                 + xml_escape("B. Collatz Tree LCA Tail P(LCA &gt; M) ~ M^-1") + "</text>")

    lxmin, lxmax = 1.0, 8.2
    lymin, lymax = -5.6, -0.2

    def sx_b(lxv): return ox + (lxv - lxmin) / (lxmax - lxmin) * cw
    def sy_b(lyv): return oy + ch - (lyv - lymin) / (lymax - lymin) * ch

    for lyv in [-5, -4, -3, -2, -1]:
        yy = sy_b(lyv)
        parts.append(f'<line x1="{ox:.1f}" y1="{yy:.1f}" x2="{ox+cw:.1f}" y2="{yy:.1f}" stroke="#21262d" stroke-width="1"/>')
        parts.append(f'<text x="{ox-6:.1f}" y="{yy+4:.1f}" fill="{muted}" font-family="monospace" font-size="10" text-anchor="end">10^{lyv}</text>')
    for lxv in [1, 2, 3, 4, 5, 6, 7, 8]:
        xx = sx_b(lxv)
        parts.append(f'<line x1="{xx:.1f}" y1="{oy:.1f}" x2="{xx:.1f}" y2="{oy+ch:.1f}" stroke="#21262d" stroke-width="1"/>')
        parts.append(f'<text x="{xx:.1f}" y="{oy+ch+15:.1f}" fill="{muted}" font-family="monospace" font-size="10" text-anchor="middle">10^{lxv}</text>')

    parts.append(f'<line x1="{ox}" y1="{oy}" x2="{ox}" y2="{oy+ch}" stroke="{muted}" stroke-width="1"/>')
    parts.append(f'<line x1="{ox}" y1="{oy+ch}" x2="{ox+cw}" y2="{oy+ch}" stroke="{muted}" stroke-width="1"/>')
    parts.append(f'<text x="{ox+cw/2:.1f}" y="{oy+ch+34:.1f}" fill="{muted}" font-family="sans-serif" font-size="11" text-anchor="middle">LCA threshold M (500k pairs per scale)</text>')
    parts.append(f'<text x="{px+14}" y="{oy+ch/2:.1f}" fill="{muted}" font-family="sans-serif" font-size="11" text-anchor="middle" transform="rotate(-90 {px+14} {oy+ch/2:.1f})">Tail probability P(LCA &gt; M)</text>')

    # Zipf M^-1 reference line anchored at C_LCA
    ref_pts = []
    for lxv in [2.5, 3.0, 4.0, 5.0, 6.0, 7.0, 7.5]:
        lyv = math.log10(c_lca) - lxv
        if lymin <= lyv <= lymax:
            ref_pts.append((sx_b(lxv), sy_b(lyv)))
    if ref_pts:
        parts.append(f'<polyline fill="none" stroke="{yellow}" stroke-width="1.6" stroke-dasharray="5,3" points="'
                     + " ".join(f"{x:.1f},{y:.1f}" for x, y in ref_pts) + '"/>')

    # Plot 10^12 (purple), 10^14 (cyan), 10^16 (orange)
    for N_sc, col, r_pt in [(10**12, purple, 2.2), (10**14, cyan, 2.6), (10**16, orange, 3.2)]:
        npairs = lca_summary[N_sc]["pairs"]
        pts = []
        for M, cnt in zip(LCA_THRESHOLDS, lca_tail[N_sc]):
            if cnt >= 5 and math.log10(M) <= lxmax:
                lv = math.log10(cnt / npairs)
                if lymin <= lv <= lymax:
                    pts.append((sx_b(math.log10(M)), sy_b(lv)))
        if pts:
            parts.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.5" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts) + '"/>')
            for x, y in pts:
                parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r_pt}" fill="{col}"/>')

    lx, ly = ox + cw - 190, oy + 10
    parts.append(f'<rect x="{lx}" y="{ly}" width="184" height="72" rx="4" fill="#0d1117" fill-opacity="0.88" stroke="{border}" stroke-width="1"/>')
    for idx, (col, lbl) in enumerate([
        (orange, "N=10^16 (500k pairs)"),
        (cyan, "N=10^14 (500k pairs)"),
        (purple, "N=10^12 (500k pairs)"),
        (yellow, f"Zipf M^-1 (MLE {beta_hat:.3f})"),
    ]):
        yy = ly + 15 + idx * 16
        parts.append(f'<line x1="{lx+8}" y1="{yy-3}" x2="{lx+24}" y2="{yy-3}" stroke="{col}" stroke-width="2"/>')
        parts.append(f'<text x="{lx+30}" y="{yy}" fill="{text_col}" font-family="monospace" font-size="9.5">{xml_escape(lbl)}</text>')

    # =========================================================================
    # Panel C: 3n+d Multi-Cycle Basin Splitting vs Bulk Cumulant Universality
    # =========================================================================
    px = pxs[2]
    ox, oy, cw, ch = px + 58, py + 42, pw - 78, ph - 98
    parts.append(f'<text x="{px + pw/2:.1f}" y="{py + 22}" fill="{text_col}" font-family="sans-serif" font-size="12.5" font-weight="bold" text-anchor="middle">'
                 + xml_escape("C. 3n+d Basin Splitting vs Bulk Universality") + "</text>")

    # Horizontal stacked bars of cycle basins at 10^14 for d in {1,5,7,11,13,17,19}
    shifts = [1, 5, 7, 11, 13, 17, 19]
    palette = [cyan, orange, green, purple, yellow, red, "#79c0ff"]
    bar_h = 26
    gap = 12
    for idx, d in enumerate(shifts):
        yy = oy + 12 + idx * (bar_h + gap)
        parts.append(f'<text x="{ox-8}" y="{yy+17}" fill="{text_col}" font-family="monospace" font-size="10.5" text-anchor="end">3n+{d}</text>')
        cycs = sorted(shift_cycles[(d, 10**14)], key=lambda x: -x[2])
        tot = cycs[0][3]
        cur_x = ox
        for ci, (cmin, clen, cnt, _) in enumerate(cycs):
            frac = cnt / tot
            bw = frac * (cw - 85)
            col = palette[ci % len(palette)]
            parts.append(f'<rect x="{cur_x:.1f}" y="{yy}" width="{max(1.0, bw):.1f}" height="{bar_h}" fill="{col}" fill-opacity="0.85" stroke="{bg}" stroke-width="0.8"/>')
            if bw >= 34:
                parts.append(f'<text x="{cur_x + bw/2:.1f}" y="{yy+16}" fill="#0d1117" font-family="monospace" font-size="9" font-weight="bold" text-anchor="middle">{frac*100:.0f}%</text>')
            cur_x += bw
        # Annotate bulk kappa1 on right side
        k1 = shift_bulk[d]["kappa1"]
        parts.append(f'<text x="{ox + cw - 78:.1f}" y="{yy+17}" fill="{muted}" font-family="monospace" font-size="9.5">k1={k1:.3f}</text>')

    parts.append(f'<text x="{ox + (cw-85)/2:.1f}" y="{oy+ch+16:.1f}" fill="{muted}" font-family="sans-serif" font-size="10.5" text-anchor="middle">'
                 + xml_escape("Basin share at 10^14 (colored by cycle); right: bulk k1 vs 3.476") + "</text>")
    parts.append(f'<text x="{ox + cw/2:.1f}" y="{oy+ch+34:.1f}" fill="{green}" font-family="monospace" font-size="10" text-anchor="middle">'
                 + xml_escape("All 7 maps share identical bulk mu_step = -0.2877, k1 = 3.476") + "</text>")

    parts.append("</svg>")
    svg_str = "\n".join(parts)
    ET.fromstring(svg_str)
    with open(OUT_SVG, "w", encoding="utf-8") as f:
        f.write(svg_str)


def main():
    mf_rows, lca_summary, lca_tail, lca_funnel, shift_bulk, shift_cycles = parse_raw(RAW_CSV)

    # =========================================================================
    # PILLAR 1: MULTIFRACTAL FREE ENERGY & DERRIDA-SPOHN FREEZING TRANSITION
    # =========================================================================
    tc_mat, alpha_mat, gamma_mat = solve_freezing_point(psi_exact_matrix)
    tc_lw, alpha_lw, gamma_lw = solve_freezing_point(psi_lw_iid)

    tot_mf_nodes = sum(r["count"] for r in mf_rows)
    print("=" * 98)
    print(f"PILLAR 1: EXACT REVERSE-TREE MULTIFRACTAL SPECTRUM & FREEZING TRANSITION (d=0..60, {tot_mf_nodes:,} NODES)")
    print(f"  Exact 2x2 transfer matrix : t_c = {tc_mat:.8f}, alpha_min = {alpha_mat:.8f}, gamma_tree* = 1/alpha_min = {gamma_mat:.6f}")
    print(f"  Lagarias-Weiss i.i.d. BP  : t_c = {tc_lw:.8f}, alpha_min = {alpha_lw:.8f}, gamma_LW*   = 1/alpha_min = {gamma_lw:.6f}")
    print("=" * 98)
    print(f"{'t':>6s} {'Exact psi(t)':>13s} {'Glassy t*a_m':>13s} {'OLS d=40..60':>13s} {'d=60 diff':>13s} {'Phase':>12s} {'Err vs Theory':>14s}")

    ds = [r["d"] for r in mf_rows[40:]]
    md = sum(ds) / len(ds)
    sdd = sum((d - md) ** 2 for d in ds)

    mf_emp_slopes = []
    for j, t in enumerate(T_GRID):
        ys = [r["lnZ"][j] for r in mf_rows[40:]]
        my = sum(ys) / len(ys)
        slope = sum((d - md) * (y - my) for d, y in zip(ds, ys)) / sdd
        diff60 = mf_rows[60]["lnZ"][j] - mf_rows[59]["lnZ"][j]
        mf_emp_slopes.append(slope)

        psi_ann = psi_exact_matrix(t)
        psi_gls = t * alpha_mat
        phase = "DELOCALIZED" if t > tc_mat else "FROZEN"
        ref = psi_ann if t > tc_mat else psi_gls
        err = slope - ref
        print(f"{t:+6.2f} {psi_ann:13.8f} {psi_gls:13.8f} {slope:13.8f} {diff60:13.8f} {phase:>12s} {err:+14.8f}")

    print("\nLeftmost Particle n_min(d) & Empirical Stopping-Time Ratio d / ln(n_min(d)):")
    for d in [20, 30, 40, 50, 55, 58, 59, 60]:
        r = mf_rows[d]
        ratio = d / math.log(r["min_n"]) if r["min_n"] > 1 else 0.0
        print(f"  d={d:2d}: L(d)={r['count']:10,d}, min_n={r['min_n']:6d}, ln(min_n)/d={math.log(r['min_n'])/d:.6f}, gamma_comp=d/ln(min_n)={ratio:.4f}")

    # =========================================================================
    # PILLAR 2: COLLATZ TREE LCA COALESCENCE LAW
    # =========================================================================
    print("\n" + "=" * 98)
    print("PILLAR 2: COLLATZ TREE LOWEST COMMON ANCESTOR (LCA) COALESCENCE LAW (500,000 PAIRS x 4 SCALES)")
    print("=" * 98)
    for N in sorted(lca_summary.keys()):
        s = lca_summary[N]
        print(f"  N = 10^{int(round(math.log10(N))):2d}: pairs={s['pairs']:,}, E[ln LCA]={s['mean_ln']:.6f}, max LCA={s['max_lca']:,}")

    # Funnel LCA spectrum at 10^14 vs 10^16
    print("\nTop Terminal-Funnel LCA Nodes (Share of All Independent Pairs):")
    print(f"{'Node':>6s} {'10^10':>10s} {'10^12':>10s} {'10^14':>10s} {'10^16':>10s}")
    f14 = lca_funnel[10**14]
    f16 = lca_funnel[10**16]
    p14 = lca_summary[10**14]["pairs"]
    p16 = lca_summary[10**16]["pairs"]
    for idx, node in enumerate(FUNNEL_NODES):
        vals = [lca_funnel[N][idx] / lca_summary[N]["pairs"] * 100.0 for N in [10**10, 10**12, 10**14, 10**16]]
        print(f"{node:6d} {vals[0]:9.3f}% {vals[1]:9.3f}% {vals[2]:9.3f}% {vals[3]:9.3f}%")
    tv_funnel = 0.5 * sum(abs(f14[i] / p14 - f16[i] / p16) for i in range(len(FUNNEL_NODES)))
    print(f"  Funnel TV distance (10^14 vs 10^16 across 14 tracked nodes) = {tv_funnel:.6f}")

    # Power-law MLE on disjoint LCA bins at 10^16 over M in [10^3, 10^8]
    print("\nLCA Tail P(LCA > M) and M * P(LCA > M) at N = 10^16 (500,000 Independent Pairs):")
    t16 = lca_tail[10**16]
    print(f"{'M':>12s} {'Count(>M)':>10s} {'P(LCA>M)':>12s} {'M * P(LCA>M)':>14s}")
    for M, cnt in zip(LCA_THRESHOLDS, t16):
        prob = cnt / p16
        print(f"{M:12,d} {cnt:10,d} {prob:12.7f} {M * prob:14.4f}")

    # Disjoint bins from M = 10^3 (idx 4) to M = 10^8 (idx 14)
    idx_lo, idx_hi = 4, 14
    edges = LCA_THRESHOLDS[idx_lo:idx_hi + 1]
    disjoint_cnts = [t16[i] - t16[i + 1] for i in range(idx_lo, idx_hi)]
    beta_hat, ci_lo, ci_hi, lrt, pval = exact_powerlaw_mle_bins(edges, disjoint_cnts)
    # Also test M in [10^4, 10^8] (idx 6..14)
    edges4 = LCA_THRESHOLDS[6:15]
    cnts4 = [t16[i] - t16[i + 1] for i in range(6, 14)]
    b4, lo4, hi4, lrt4, p4 = exact_powerlaw_mle_bins(edges4, cnts4)
    c_lca = sum(LCA_THRESHOLDS[i] * (t16[i] / p16) for i in range(6, 12)) / 6.0

    print(f"\nExact Disjoint-Bin Power-Law MLE for P(LCA > M) ~ C * M^(-beta) at 10^16:")
    print(f"  M in [10^3, 10^8] ({sum(disjoint_cnts):,} events): beta = {beta_hat:.5f}, 95% CI [{ci_lo:.5f}, {ci_hi:.5f}], LRT(beta=1)={lrt:.4f}, p={pval:.4f}")
    print(f"  M in [10^4, 10^8] ({sum(cnts4):,} events): beta = {b4:.5f}, 95% CI [{lo4:.5f}, {hi4:.5f}], LRT(beta=1)={lrt4:.4f}, p={p4:.4f}")
    print(f"  Mean prefactor C_LCA = M * P(LCA > M) over [10^4, 3e6]: {c_lca:.4f}")

    # =========================================================================
    # PILLAR 3: 3n+d MULTI-CYCLE BASINS & BULK CUMULANT UNIVERSALITY
    # =========================================================================
    print("\n" + "=" * 98)
    print("PILLAR 3: GENERALIZED 3n+d MULTI-CYCLE BASINS & BULK CUMULANT UNIVERSALITY (d in {1,5,7,11,13,17,19})")
    print(f"Exact Bulk Theory: v_step = 2.000000, mu_step = {DRIFT_THEORY:.6f}, kappa_1 = {KAPPA1_THEORY:.6f}, kappa_2 = {KAPPA2_THEORY:.6f}")
    print("=" * 98)
    print(f"{'Map':>6s} {'Timeouts':>9s} {'v_step':>10s} {'mu_step':>10s} {'kappa_1':>10s} {'kappa_2':>10s} {'#Cycles':>8s} {'Basin TV(1e6 vs 1e14)':>22s}")
    for d in [1, 5, 7, 11, 13, 17, 19]:
        sb = shift_bulk[d]
        c6 = {(cmin, clen): cnt / tot for (cmin, clen, cnt, tot) in shift_cycles[(d, 10**6)]}
        c14 = {(cmin, clen): cnt / tot for (cmin, clen, cnt, tot) in shift_cycles[(d, 10**14)]}
        all_keys = sorted(set(c6.keys()) | set(c14.keys()))
        tv_b = 0.5 * sum(abs(c6.get(k, 0.0) - c14.get(k, 0.0)) for k in all_keys)
        print(f"3n+{d:<3d} {sb['timeouts']:9d} {sb['v_step']:10.6f} {sb['mu_step']:10.6f} {sb['kappa1']:10.6f} {sb['kappa2']:10.4f} {len(all_keys):8d} {tv_b:22.6f}")

    print("\nDiscovered Positive Cycles & Basin Probabilities (10^6 Exhaustive vs 10^14 Uniform):")
    for d in [1, 5, 7, 11, 13, 17, 19]:
        c6 = {(cmin, clen): cnt / tot for (cmin, clen, cnt, tot) in shift_cycles[(d, 10**6)]}
        c14 = {(cmin, clen): cnt / tot for (cmin, clen, cnt, tot) in shift_cycles[(d, 10**14)]}
        all_keys = sorted(set(c6.keys()) | set(c14.keys()))
        parts_s = []
        for k in all_keys:
            parts_s.append(f"(min={k[0]}, L={k[1]}: {c6.get(k,0)*100:.2f}% -> {c14.get(k,0)*100:.2f}%)")
        print(f"  3n+{d:<2d}: " + "; ".join(parts_s))

    build_svg(mf_emp_slopes, tc_mat, alpha_mat, lca_tail, lca_summary, b4, c_lca, shift_bulk, shift_cycles)
    print(f"\nWrote validated SVG figure to {OUT_SVG}")


if __name__ == "__main__":
    main()
