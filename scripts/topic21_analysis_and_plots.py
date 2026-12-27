#!/usr/bin/env python3
"""
Topic 21 Analysis & SVG Plotter (Python 3.12 stdlib only):
  Pillar 1: Exact 2-Adic x 3-Adic (mod 16 x mod 27) & 3-Adic x 5-Adic CRT Factorization (10^16 BULK vs FULL)
  Pillar 2: Exhaustive 10^8 Record-Breaking Catalog (K, P, R, G) vs Renyi (1962) Record Theory + Big-Int Check
  Pillar 3: Supercritical 5n+d Shift Universality of Cramer-Lundberg Exponent theta*(5) = -0.349081 (d in {1,3,7,9,11,13})

Reads:  data/topic21_crt_records_5n_plus_d_raw.csv
Writes: data/crt_records_5n_plus_d.svg
"""

import csv
import math
import xml.etree.ElementTree as ET

RAW_CSV = "data/topic21_crt_records_5n_plus_d_raw.csv"
OUT_SVG = "data/crt_records_5n_plus_d.svg"

LN2 = math.log(2.0)
EULER_GAMMA = 0.5772156649015329
RENYI_MEAN_50M = math.log(5e7) + EULER_GAMMA
RENYI_SD_50M = math.sqrt(math.log(5e7) + EULER_GAMMA - (math.pi ** 2) / 6.0)


def xml_escape(s: str) -> str:
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def solve_crandall_theta(a: int) -> float:
    """Solve a^theta = 2^(theta+1) - 1 for non-trivial root theta*(a)."""
    def f(th: float) -> float:
        return (a ** th) - (2.0 ** (th + 1.0)) + 1.0
    lo, hi = -0.99, -0.01
    assert f(lo) > 0.0 and f(hi) < 0.0
    for _ in range(100):
        m = 0.5 * (lo + hi)
        if f(m) > 0.0:
            lo = m
        else:
            hi = m
    return 0.5 * (lo + hi)


THETA5_EXACT = solve_crandall_theta(5)  # -0.34908090


def analyze_contingency(flat: list[int], rows: int, cols: int):
    tot = sum(flat)
    row_s = [sum(flat[r * cols:(r + 1) * cols]) for r in range(rows)]
    col_s = [sum(flat[r * cols + c] for r in range(rows)) for c in range(cols)]

    tv = 0.0
    mi = 0.0
    chi2 = 0.0
    for r in range(rows):
        pr = row_s[r] / tot
        for c in range(cols):
            pc = col_s[c] / tot
            p_prod = pr * pc
            obs = flat[r * cols + c]
            p_obs = obs / tot
            tv += 0.5 * abs(p_obs - p_prod)
            if obs > 0 and p_prod > 0:
                mi += p_obs * math.log2(p_obs / p_prod)
            exp_c = tot * p_prod
            if exp_c > 0:
                chi2 += ((obs - exp_c) ** 2) / exp_c
    df = (rows - 1) * (cols - 1)
    mm_bias = df / (2.0 * tot * LN2)
    mi_mm = mi - mm_bias
    z_chi2 = (chi2 - df) / math.sqrt(2.0 * df)
    return tot, tv, mi, mi_mm, chi2, df, z_chi2


def poisson_powerlaw_mle(Ns: list[int], trials: list[int], hits: list[int], theta0: float):
    """
    Exact Poisson MLE for rate lambda_i = C * (0.75 * N_i)^theta on independent shells [N_i/2, N_i].
    Profile out C_hat(theta) = sum(hits) / sum(trials_i * x_i^theta).
    """
    xs = [0.75 * n for n in Ns]
    tot_h = sum(hits)
    if tot_h == 0:
        return (float("nan"),) * 5

    def loglik(th: float) -> float:
        denom = sum(tr * (x ** th) for tr, x in zip(trials, xs))
        if denom <= 0.0:
            return -1e30
        c = tot_h / denom
        ll = 0.0
        for h, tr, x in zip(hits, trials, xs):
            lam = c * tr * (x ** th)
            if h > 0:
                ll += h * math.log(lam) - lam
            else:
                ll -= lam
        return ll

    a, b = -1.2, 0.2
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    c1 = b - gr * (b - a)
    c2 = a + gr * (b - a)
    f1, f2 = loglik(c1), loglik(c2)
    for _ in range(80):
        if f1 < f2:
            a = c1; c1 = c2; f1 = f2; c2 = a + gr * (b - a); f2 = loglik(c2)
        else:
            b = c2; c2 = c1; f2 = f1; c1 = b - gr * (b - a); f1 = loglik(c1)
    that = 0.5 * (a + b)
    ll_max = loglik(that)
    target = ll_max - 1.9207294103470658

    la, lb = -1.5, that
    for _ in range(70):
        m = 0.5 * (la + lb)
        if loglik(m) < target: la = m
        else: lb = m
    ha, hb = that, 0.5
    for _ in range(70):
        m = 0.5 * (ha + hb)
        if loglik(m) > target: ha = m
        else: hb = m
    lrt = max(0.0, 2.0 * (ll_max - loglik(theta0)))
    pval = math.erfc(math.sqrt(lrt / 2.0))
    return that, 0.5 * (la + lb), 0.5 * (ha + hb), lrt, pval


def verify_collatz_bigint(n0: int):
    """Exact Python arbitrary-precision verification of odd steps K, odd peak P, and odd glide G."""
    cur = n0
    pk = n0
    k = 0
    g = 0
    while cur > 1:
        y = 3 * cur + 1
        cur = y >> ((y & -y).bit_length() - 1)
        k += 1
        if cur > pk:
            pk = cur
        if g == 0 and cur < n0:
            g = k
    return k, pk, pk / n0, g


def parse_raw(path: str):
    crt_meta = {}
    crt_2_3 = {}
    crt_3_5 = {}
    recs = {"K": [], "P": [], "R": [], "G": []}
    super5 = {}
    super5_cyc = {}

    with open(path, newline="") as f:
        for row in csv.reader(f):
            if not row:
                continue
            tag = row[0]
            if tag == "CRT_META":
                crt_meta[row[1]] = int(row[2])
            elif tag == "CRT_2_3":
                crt_2_3[row[1]] = [int(x) for x in row[2:]]
            elif tag == "CRT_3_5":
                crt_3_5[row[1]] = [int(x) for x in row[2:]]
            elif tag == "REC":
                recs[row[1]].append((int(row[2]), int(row[3]), float(row[4])))
            elif tag == "SUPER5":
                d = int(row[1])
                super5.setdefault(d, []).append({
                    "N": int(row[2]),
                    "samples": int(row[3]),
                    "escaped": int(row[4]),
                    "timeouts": int(row[5]),
                    "hit1000": int(row[6]),
                    "hit100": int(row[7]),
                    "cyc_hits": int(row[8]),
                })
            elif tag == "SUPER5_CYC":
                d = int(row[1])
                super5_cyc.setdefault(d, []).append((int(row[2]), int(row[3]), int(row[4])))
    return crt_meta, crt_2_3, crt_3_5, recs, super5, super5_cyc


def build_svg(crt_summary, recs, super5_fits):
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
        + xml_escape("Topic 21: CRT 2-Adic x 3-Adic Factorization, 10^8 Renyi Records, and 5n+d Supercritical Universality")
        + "</text>",
    ]

    pw, ph = 420, 385
    py = 48
    pxs = [25, 480, 935]
    for px in pxs:
        parts.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="8" fill="{panel_bg}" stroke="{border}" stroke-width="1"/>')

    # =========================================================================
    # Panel A: CRT Mutual Information & TV (BULK vs FULL, log10 scale)
    # =========================================================================
    px = pxs[0]
    ox, oy, cw, ch = px + 58, py + 42, pw - 78, ph - 98
    parts.append(f'<text x="{px + pw/2:.1f}" y="{py + 22}" fill="{text_col}" font-family="sans-serif" font-size="12.5" font-weight="bold" text-anchor="middle">'
                 + xml_escape("A. CRT Product-Measure TV (BULK vs FULL at 10^16)") + "</text>")

    lmin, lmax = -4.0, -0.5
    def sy_a(lv): return oy + ch - (lv - lmin) / (lmax - lmin) * ch

    for lv in [-4, -3, -2, -1]:
        yy = sy_a(lv)
        parts.append(f'<line x1="{ox:.1f}" y1="{yy:.1f}" x2="{ox+cw:.1f}" y2="{yy:.1f}" stroke="#21262d" stroke-width="1"/>')
        parts.append(f'<text x="{ox-6:.1f}" y="{yy+4:.1f}" fill="{muted}" font-family="monospace" font-size="10" text-anchor="end">10^{lv}</text>')

    parts.append(f'<line x1="{ox}" y1="{oy}" x2="{ox}" y2="{oy+ch}" stroke="{muted}" stroke-width="1"/>')
    parts.append(f'<line x1="{ox}" y1="{oy+ch}" x2="{ox+cw}" y2="{oy+ch}" stroke="{muted}" stroke-width="1"/>')
    parts.append(f'<text x="{ox+cw/2:.1f}" y="{oy+ch+34:.1f}" fill="{muted}" font-family="sans-serif" font-size="11" text-anchor="middle">CRT joint table (25M BULK vs 38.8M FULL steps)</text>')
    parts.append(f'<text x="{px+14}" y="{oy+ch/2:.1f}" fill="{muted}" font-family="sans-serif" font-size="11" text-anchor="middle" transform="rotate(-90 {px+14} {oy+ch/2:.1f})">TV distance from product measure</text>')

    bars = [
        ("2x3 BULK", crt_summary[("2x3", "BULK")]["tv"], cyan),
        ("2x3 FULL", crt_summary[("2x3", "FULL")]["tv"], orange),
        ("3x5 BULK", crt_summary[("3x5", "BULK")]["tv"], green),
        ("3x5 FULL", crt_summary[("3x5", "FULL")]["tv"], red),
    ]
    bw = 54
    step_x = cw / len(bars)
    for idx, (lbl, tv, col) in enumerate(bars):
        cx = ox + (idx + 0.5) * step_x
        lv = max(lmin, min(lmax, math.log10(max(1e-6, tv))))
        ytop = sy_a(lv)
        bh = (oy + ch) - ytop
        parts.append(f'<rect x="{cx - bw/2:.1f}" y="{ytop:.1f}" width="{bw}" height="{bh:.1f}" fill="{col}" fill-opacity="0.85" rx="3"/>')
        parts.append(f'<text x="{cx:.1f}" y="{ytop - 6:.1f}" fill="{text_col}" font-family="monospace" font-size="9.5" text-anchor="middle">{tv:.5f}</text>')
        parts.append(f'<text x="{cx:.1f}" y="{oy+ch+15:.1f}" fill="{text_col}" font-family="monospace" font-size="9.5" text-anchor="middle">{xml_escape(lbl)}</text>')

    # =========================================================================
    # Panel B: Exhaustive 10^8 Cumulative Record Counts vs Renyi ln(M)+gamma
    # =========================================================================
    px = pxs[1]
    ox, oy, cw, ch = px + 58, py + 42, pw - 78, ph - 98
    parts.append(f'<text x="{px + pw/2:.1f}" y="{py + 22}" fill="{text_col}" font-family="sans-serif" font-size="12.5" font-weight="bold" text-anchor="middle">'
                 + xml_escape("B. Exhaustive 10^8 Records vs Renyi ln(M)+gamma") + "</text>")

    xmin_b, xmax_b = 1.0, 8.0
    ymin_b, ymax_b = 0.0, 75.0

    def sx_b(lx): return ox + (lx - xmin_b) / (xmax_b - xmin_b) * cw
    def sy_b(c): return oy + ch - (c - ymin_b) / (ymax_b - ymin_b) * ch

    for cv in [0, 15, 30, 45, 60, 75]:
        yy = sy_b(cv)
        parts.append(f'<line x1="{ox:.1f}" y1="{yy:.1f}" x2="{ox+cw:.1f}" y2="{yy:.1f}" stroke="#21262d" stroke-width="1"/>')
        parts.append(f'<text x="{ox-6:.1f}" y="{yy+4:.1f}" fill="{muted}" font-family="monospace" font-size="10" text-anchor="end">{cv}</text>')
    for lv in [1, 2, 3, 4, 5, 6, 7, 8]:
        xx = sx_b(lv)
        parts.append(f'<line x1="{xx:.1f}" y1="{oy:.1f}" x2="{xx:.1f}" y2="{oy+ch:.1f}" stroke="#21262d" stroke-width="1"/>')
        parts.append(f'<text x="{xx:.1f}" y="{oy+ch+15:.1f}" fill="{muted}" font-family="monospace" font-size="10" text-anchor="middle">10^{lv}</text>')

    parts.append(f'<line x1="{ox}" y1="{oy}" x2="{ox}" y2="{oy+ch}" stroke="{muted}" stroke-width="1"/>')
    parts.append(f'<line x1="{ox}" y1="{oy+ch}" x2="{ox+cw}" y2="{oy+ch}" stroke="{muted}" stroke-width="1"/>')
    parts.append(f'<text x="{ox+cw/2:.1f}" y="{oy+ch+34:.1f}" fill="{muted}" font-family="sans-serif" font-size="11" text-anchor="middle">Cutoff N (exhaustive 50,000,000 odds)</text>')
    parts.append(f'<text x="{px+14}" y="{oy+ch/2:.1f}" fill="{muted}" font-family="sans-serif" font-size="11" text-anchor="middle" transform="rotate(-90 {px+14} {oy+ch/2:.1f})">Cumulative record count</text>')

    # Renyi stationary line ln(N/2) + gamma
    ren_pts = [(sx_b(lv), sy_b(math.log(0.5 * (10.0 ** lv)) + EULER_GAMMA)) for lv in [1, 2, 3, 4, 5, 6, 7, 8]]
    parts.append(f'<polyline fill="none" stroke="{yellow}" stroke-width="1.8" stroke-dasharray="5,3" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in ren_pts) + '"/>')

    for key, col in [("K", orange), ("P", purple), ("R", cyan), ("G", green)]:
        pts = []
        for idx, (n_val, _, _) in enumerate(recs[key], start=1):
            if n_val >= 10:
                pts.append((sx_b(math.log10(n_val)), sy_b(min(ymax_b, idx))))
        pts.append((sx_b(8.0), sy_b(min(ymax_b, len(recs[key])))))
        parts.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.8" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts) + '"/>')

    lx, ly = ox + 8, oy + 8
    parts.append(f'<rect x="{lx}" y="{ly}" width="184" height="86" rx="4" fill="#0d1117" fill-opacity="0.88" stroke="{border}" stroke-width="1"/>')
    for idx, (col, lbl) in enumerate([
        (orange, f"K stopping ({len(recs['K'])})"),
        (purple, f"P peak val ({len(recs['P'])})"),
        (cyan, f"R peak ratio ({len(recs['R'])})"),
        (green, f"G glide ({len(recs['G'])})"),
        (yellow, f"Renyi i.i.d. ({RENYI_MEAN_50M:.1f})"),
    ]):
        yy = ly + 14 + idx * 16
        parts.append(f'<line x1="{lx+8}" y1="{yy-3}" x2="{lx+24}" y2="{yy-3}" stroke="{col}" stroke-width="2"/>')
        parts.append(f'<text x="{lx+30}" y="{yy}" fill="{text_col}" font-family="monospace" font-size="9.2">{xml_escape(lbl)}</text>')

    # =========================================================================
    # Panel C: Supercritical 5n+d Shift Universality (theta_hat & 95% CIs)
    # =========================================================================
    px = pxs[2]
    ox, oy, cw, ch = px + 58, py + 42, pw - 78, ph - 98
    parts.append(f'<text x="{px + pw/2:.1f}" y="{py + 22}" fill="{text_col}" font-family="sans-serif" font-size="12.5" font-weight="bold" text-anchor="middle">'
                 + xml_escape("C. 5n+d Supercritical Capture Exponent theta*(5)") + "</text>")

    tmin_c, tmax_c = -0.45, -0.25
    def sy_c(th): return oy + ch - (th - tmin_c) / (tmax_c - tmin_c) * ch

    for tv in [-0.45, -0.40, -0.35, -0.30, -0.25]:
        yy = sy_c(tv)
        parts.append(f'<line x1="{ox:.1f}" y1="{yy:.1f}" x2="{ox+cw:.1f}" y2="{yy:.1f}" stroke="#21262d" stroke-width="1"/>')
        parts.append(f'<text x="{ox-6:.1f}" y="{yy+4:.1f}" fill="{muted}" font-family="monospace" font-size="9.5" text-anchor="end">{tv:.2f}</text>')

    # Exact Crandall theta*(5) = -0.349081 horizontal dashed line
    y_th5 = sy_c(THETA5_EXACT)
    parts.append(f'<line x1="{ox:.1f}" y1="{y_th5:.1f}" x2="{ox+cw:.1f}" y2="{y_th5:.1f}" stroke="{yellow}" stroke-width="1.6" stroke-dasharray="5,3"/>')
    parts.append(f'<text x="{ox+cw-4:.1f}" y="{y_th5-6:.1f}" fill="{yellow}" font-family="monospace" font-size="9.5" text-anchor="end">theta*(5)={THETA5_EXACT:.4f}</text>')

    parts.append(f'<line x1="{ox}" y1="{oy}" x2="{ox}" y2="{oy+ch}" stroke="{muted}" stroke-width="1"/>')
    parts.append(f'<line x1="{ox}" y1="{oy+ch}" x2="{ox+cw}" y2="{oy+ch}" stroke="{muted}" stroke-width="1"/>')
    parts.append(f'<text x="{ox+cw/2:.1f}" y="{oy+ch+34:.1f}" fill="{muted}" font-family="sans-serif" font-size="11" text-anchor="middle">Supercritical map 5n + d (1e5..1e8 MLE + 95% CI)</text>')
    parts.append(f'<text x="{px+14}" y="{oy+ch/2:.1f}" fill="{muted}" font-family="sans-serif" font-size="11" text-anchor="middle" transform="rotate(-90 {px+14} {oy+ch/2:.1f})">Capture exponent theta_hat</text>')

    step_c = cw / len(super5_fits)
    for idx, frow in enumerate(super5_fits):
        cx = ox + (idx + 0.5) * step_c
        in_ci = frow["lo"] <= THETA5_EXACT <= frow["hi"]
        col = green if in_ci else red
        ylo = sy_c(max(tmin_c, frow["lo"]))
        yhi = sy_c(min(tmax_c, frow["hi"]))
        ym = sy_c(max(tmin_c, min(tmax_c, frow["th"])))
        parts.append(f'<line x1="{cx:.1f}" y1="{ylo:.1f}" x2="{cx:.1f}" y2="{yhi:.1f}" stroke="{col}" stroke-width="2.2"/>')
        parts.append(f'<line x1="{cx-6:.1f}" y1="{ylo:.1f}" x2="{cx+6:.1f}" y2="{ylo:.1f}" stroke="{col}" stroke-width="1.6"/>')
        parts.append(f'<line x1="{cx-6:.1f}" y1="{yhi:.1f}" x2="{cx+6:.1f}" y2="{yhi:.1f}" stroke="{col}" stroke-width="1.6"/>')
        parts.append(f'<circle cx="{cx:.1f}" cy="{ym:.1f}" r="4.0" fill="{col}"/>')
        parts.append(f'<text x="{cx:.1f}" y="{oy+ch+15:.1f}" fill="{text_col}" font-family="monospace" font-size="9.5" text-anchor="middle">5n+{frow["d"]}</text>')

    parts.append("</svg>")
    svg_str = "\n".join(parts)
    ET.fromstring(svg_str)
    with open(OUT_SVG, "w", encoding="utf-8") as f:
        f.write(svg_str)


def main():
    crt_meta, crt_2_3, crt_3_5, recs, super5, super5_cyc = parse_raw(RAW_CSV)

    # =========================================================================
    # PILLAR 1: EXACT CRT FACTORIZATION
    # =========================================================================
    print("=" * 100)
    print("PILLAR 1: EXACT 2-ADIC x 3-ADIC (8x18=144) & 3-ADIC x 5-ADIC (18x5=90) CRT FACTORIZATION AT 10^16")
    print("=" * 100)
    print(f"{'Table':>10s} {'Mode':>5s} {'Steps':>11s} {'TV(prod)':>11s} {'I_raw(b)':>11s} {'I_MM(b)':>11s} {'chi2':>10s} {'df':>4s} {'z_chi2':>9s}")
    crt_summary = {}
    for name, tab_dict, r_dim, c_dim in [("2x3", crt_2_3, 8, 18), ("3x5", crt_3_5, 18, 5)]:
        for mode in ["BULK", "FULL"]:
            tot, tv, mi, mi_mm, chi2, df, z = analyze_contingency(tab_dict[mode], r_dim, c_dim)
            crt_summary[(name, mode)] = {"tv": tv, "mi_mm": mi_mm, "chi2": chi2, "df": df, "z": z}
            print(f"{name:>10s} {mode:>5s} {tot:11,d} {tv:11.7f} {mi:11.7f} {mi_mm:11.7f} {chi2:10.2f} {df:4d} {z:+9.2f}")

    # =========================================================================
    # PILLAR 2: EXHAUSTIVE 10^8 RECORD-BREAKING CATALOG & RENYI (1962) THEORY
    # =========================================================================
    print("\n" + "=" * 100)
    print(f"PILLAR 2: EXHAUSTIVE 10^8 RECORD-BREAKING CATALOG (50,000,000 Odds) vs RENYI (1962)")
    print(f"Exact Renyi i.i.d. stationary benchmark: E[Count] = ln(5e7) + gamma = {RENYI_MEAN_50M:.4f} +/- {RENYI_SD_50M:.4f}; E[Delta ln n] = 1.0000")
    print("=" * 100)
    print(f"{'Family':>8s} {'Count':>7s} {'z_Renyi':>8s} {'Mean d(ln n) [n>=100]':>22s} {'Top Record n <= 10^8':>22s} {'Top Value':>22s} {'BigInt Check':>13s}")
    for key in ["K", "P", "R", "G"]:
        lst = recs[key]
        cnt = len(lst)
        z_r = (cnt - RENYI_MEAN_50M) / RENYI_SD_50M
        ns_big = [e[0] for e in lst if e[0] >= 100]
        mean_dl = sum(math.log(ns_big[i + 1] / ns_big[i]) for i in range(len(ns_big) - 1)) / max(1, len(ns_big) - 1)
        top_n, top_u64, top_dbl = lst[-1]
        bk, bp, br, bg = verify_collatz_bigint(top_n)
        ok = (key == "K" and bk == top_u64) or (key == "P" and bp == top_u64) or (key == "R" and abs(br - top_dbl) / br < 1e-10) or (key == "G" and bg == top_u64)
        val_str = f"{top_dbl:,.2f}" if key == "R" else f"{top_u64:,d}"
        print(f"{key:>8s} {cnt:7d} {z_r:+8.2f} {mean_dl:22.4f} {top_n:22,d} {val_str:>22s} {'EXACT OK' if ok else 'MISMATCH':>13s}")

    # =========================================================================
    # PILLAR 3: SUPERCRITICAL 5n+d SHIFT UNIVERSALITY
    # =========================================================================
    print("\n" + "=" * 100)
    print(f"PILLAR 3: SUPERCRITICAL 5n+d SHIFT UNIVERSALITY (Exact Crandall theta*(5) = {THETA5_EXACT:.8f})")
    print("=" * 100)
    print(f"{'Map':>6s} {'Timeouts':>9s} {'Events(1e5..1e8)':>17s} {'MLE theta':>11s} {'95% Profile CI':>25s} {'LRT':>8s} {'p-value':>9s} {'Status':>8s}")
    super5_fits = []
    for d in [1, 3, 7, 9, 11, 13]:
        rows = super5[d]
        tot_to = sum(r["timeouts"] for r in rows)
        sub = [r for r in rows if r["N"] >= 100000]
        Ns = [r["N"] for r in sub]
        trs = [r["samples"] for r in sub]
        hits = [r["hit1000"] for r in sub]
        th, lo, hi, lrt, pval = poisson_powerlaw_mle(Ns, trs, hits, THETA5_EXACT)
        status = "IN" if (lo <= THETA5_EXACT <= hi) else "OUT"
        print(f"5n+{d:<3d} {tot_to:9d} {sum(hits):17,d} {th:11.6f} [{lo:+.6f}, {hi:+.6f}] {lrt:8.4f} {pval:9.4f} {status:>8s}")
        super5_fits.append({"d": d, "th": th, "lo": lo, "hi": hi, "p": pval, "events": sum(hits)})

    print("\nDiscovered Positive Cycles in Supercritical 5n+d Maps (1e4..1e8, 500k orbits/map):")
    for d in [1, 3, 7, 9, 11, 13]:
        cycs = sorted(super5_cyc.get(d, []), key=lambda x: -x[2])
        s = "; ".join(f"(min={c[0]}, L={c[1]}: {c[2]} hits)" for c in cycs)
        print(f"  5n+{d:<2d}: {s if s else 'none'}")

    build_svg(crt_summary, recs, super5_fits)
    print(f"\nWrote validated SVG figure to {OUT_SVG}")


if __name__ == "__main__":
    main()
