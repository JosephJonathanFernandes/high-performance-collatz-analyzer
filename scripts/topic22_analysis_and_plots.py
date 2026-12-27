#!/usr/bin/env python3
"""
Topic 22 Analysis & SVG Plotter (Python 3.12 stdlib only):
  Pillar 1: Exact Radix-2 FFT Dyadic Power Spectrum & 2-Adic Autocorrelation Comb of K(n) (65,536 odds at 10^9 & 10^15)
  Pillar 2: Post-Terras (k > log2 N) Parity-Vector Hamming Weight W_k (k=16,32,64,128) & Conditional Non-Glide W_k
  Pillar 3: Exact Zero-Sampling Enumeration of All Three 3n-1 Compressed Reverse Trees (Basins 1, 5, 17; d = 0..54)

Reads:  data/topic22_fft_terras_3n_minus_1_raw.csv
Writes: data/fft_terras_3n_minus_1_trees.svg
"""

import csv
import math
import xml.etree.ElementTree as ET

RAW_CSV = "data/topic22_fft_terras_3n_minus_1_raw.csv"
OUT_SVG = "data/fft_terras_3n_minus_1_trees.svg"

LN2 = math.log(2.0)
LN3 = math.log(3.0)
MU_REV = LN2 - 0.25 * LN3  # 0.41849411 nats/step
SIGMA2_REV = 0.22630293015235906  # exact d^2/dt^2 ln lambda_1(0)


def xml_escape(s: str) -> str:
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def exact_binomial_probs(k: int) -> list[float]:
    tot = float(1 << k)
    return [math.comb(k, w) / tot for w in range(k + 1)]


def exact_noglide_weight_dp(k_max: int) -> dict[int, list[float]]:
    """
    Exact compressed-step Terras-Everett DP for conditional Hamming weight W_k given NO GLIDE by step k:
    At compressed step j (1..k_max), state is w = number of odd steps so far.
    No-glide condition after step j: 3^w / 2^j > 1  <=>  3^w > 2^j.
    Returns exact conditional P(W_k = w | no glide through k) for k = 32, 64.
    """
    p3 = [3 ** w for w in range(k_max + 1)]
    dp = {0: 1.0}
    out = {}
    for j in range(1, k_max + 1):
        p2 = 1 << j
        new_dp = {}
        for w, prob in dp.items():
            # Even step (prob 0.5): w stays w
            if p3[w] > p2:
                new_dp[w] = new_dp.get(w, 0.0) + 0.5 * prob
            # Odd step (prob 0.5): w -> w + 1
            if p3[w + 1] > p2:
                new_dp[w + 1] = new_dp.get(w + 1, 0.0) + 0.5 * prob
        dp = new_dp
        if j in (32, 64):
            s = sum(dp.values())
            vec = [dp.get(w, 0.0) / s for w in range(j + 1)]
            out[j] = (s, vec)
    return out


def chi2_and_tv(obs: list[int], probs: list[float]):
    tot = sum(obs)
    tv = 0.5 * sum(abs(c / tot - p) for c, p in zip(obs, probs))
    chi2 = 0.0
    df = 0
    for c, p in zip(obs, probs):
        exp = tot * p
        if exp >= 5.0:
            chi2 += ((c - exp) ** 2) / exp
            df += 1
    df = max(1, df - 1)
    z = (chi2 - df) / math.sqrt(2.0 * df)
    mean_o = sum(i * c for i, c in enumerate(obs)) / tot
    var_o = sum(((i - mean_o) ** 2) * c for i, c in enumerate(obs)) / tot
    return tot, tv, chi2, df, z, mean_o, var_o


def parse_raw(path: str):
    fft_meta = {}
    autocorr = {}
    fft_dyadic = {}
    terras_meta = None
    terras_w = {}
    m3_trees = {}

    with open(path, newline="") as f:
        for row in csv.reader(f):
            if not row:
                continue
            tag = row[0]
            if tag == "FFT_META":
                fft_meta[int(row[1])] = {"M": int(row[2]), "mean": float(row[3]), "var": float(row[4])}
            elif tag == "AUTOCORR":
                autocorr.setdefault(int(row[1]), []).append((int(row[2]), int(row[3]), float(row[4])))
            elif tag == "FFT_DYADIC":
                fft_dyadic.setdefault(int(row[1]), []).append((int(row[2]), int(row[3]), float(row[4]), float(row[5])))
            elif tag == "TERRAS_META":
                terras_meta = (int(row[1]), int(row[2]), int(row[3]))
            elif tag.startswith("TERRAS_W"):
                terras_w[tag] = [int(x) for x in row[1:]]
            elif tag == "M3_TREE":
                seed = int(row[1])
                m3_trees.setdefault(seed, []).append({
                    "d": int(row[2]),
                    "total": int(row[3]),
                    "m0": int(row[4]),
                    "m1": int(row[5]),
                    "m2": int(row[6]),
                    "odd": int(row[7]),
                    "mean_ln": float(row[8]),
                    "var_ln": float(row[9]),
                })
    return fft_meta, autocorr, fft_dyadic, terras_meta, terras_w, m3_trees


def build_svg(fft_dyadic, autocorr, terras_w, ng_dp, m3_trees):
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
        + xml_escape("Topic 22: Dyadic FFT Spectrum of K(n), Post-Terras Binomial Equidistribution, and 3n-1 Reverse Trees")
        + "</text>",
    ]

    pw, ph = 420, 385
    py = 48
    pxs = [25, 480, 935]
    for px in pxs:
        parts.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="8" fill="{panel_bg}" stroke="{border}" stroke-width="1"/>')

    # =========================================================================
    # Panel A: Exact Dyadic FFT Mean PSD by Dyadic Order r (10^9 vs 10^15)
    # =========================================================================
    px = pxs[0]
    ox, oy, cw, ch = px + 58, py + 42, pw - 78, ph - 98
    parts.append(f'<text x="{px + pw/2:.1f}" y="{py + 22}" fill="{text_col}" font-family="sans-serif" font-size="12.5" font-weight="bold" text-anchor="middle">'
                 + xml_escape("A. Dyadic FFT Power Spectrum of K(n) (M=65,536)") + "</text>")

    rmin, rmax = 1, 16
    lmin, lmax = -0.3, 3.0

    def sx_a(r): return ox + (r - rmin) / (rmax - rmin) * cw
    def sy_a(lv): return oy + ch - (lv - lmin) / (lmax - lmin) * ch

    for lv in [0, 1, 2, 3]:
        yy = sy_a(lv)
        col = yellow if lv == 0 else "#21262d"
        dash = ' stroke-dasharray="4,3"' if lv == 0 else ""
        parts.append(f'<line x1="{ox:.1f}" y1="{yy:.1f}" x2="{ox+cw:.1f}" y2="{yy:.1f}" stroke="{col}" stroke-width="1"{dash}/>')
        parts.append(f'<text x="{ox-6:.1f}" y="{yy+4:.1f}" fill="{muted}" font-family="monospace" font-size="10" text-anchor="end">10^{lv}</text>')
    for rv in [1, 4, 8, 12, 16]:
        xx = sx_a(rv)
        parts.append(f'<line x1="{xx:.1f}" y1="{oy:.1f}" x2="{xx:.1f}" y2="{oy+ch:.1f}" stroke="#21262d" stroke-width="1"/>')
        parts.append(f'<text x="{xx:.1f}" y="{oy+ch+15:.1f}" fill="{muted}" font-family="monospace" font-size="10" text-anchor="middle">{rv}</text>')

    parts.append(f'<line x1="{ox}" y1="{oy}" x2="{ox}" y2="{oy+ch}" stroke="{muted}" stroke-width="1"/>')
    parts.append(f'<line x1="{ox}" y1="{oy+ch}" x2="{ox+cw}" y2="{oy+ch}" stroke="{muted}" stroke-width="1"/>')
    parts.append(f'<text x="{ox+cw/2:.1f}" y="{oy+ch+34:.1f}" fill="{muted}" font-family="sans-serif" font-size="11" text-anchor="middle">Dyadic frequency order r (f = odd / 2^r)</text>')
    parts.append(f'<text x="{px+14}" y="{oy+ch/2:.1f}" fill="{muted}" font-family="sans-serif" font-size="11" text-anchor="middle" transform="rotate(-90 {px+14} {oy+ch/2:.1f})">Mean normalized PSD (white noise = 1)</text>')

    for N0, col in [(1000000001, cyan), (1000000000000001, orange)]:
        pts = [(sx_a(r), sy_a(max(lmin, min(lmax, math.log10(max(1e-6, mpsd)))))) for (r, _, mpsd, _) in fft_dyadic[N0]]
        parts.append(f'<polyline fill="none" stroke="{col}" stroke-width="2" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts) + '"/>')
        for x, y in pts:
            parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.8" fill="{col}"/>')

    lx, ly = ox + cw - 176, oy + 8
    parts.append(f'<rect x="{lx}" y="{ly}" width="170" height="56" rx="4" fill="#0d1117" fill-opacity="0.88" stroke="{border}" stroke-width="1"/>')
    for idx, (col, lbl) in enumerate([
        (cyan, "N0 = 10^9 (65,536 odds)"),
        (orange, "N0 = 10^15 (65,536 odds)"),
        (yellow, "White noise PSD = 1.0"),
    ]):
        yy = ly + 15 + idx * 16
        parts.append(f'<line x1="{lx+8}" y1="{yy-3}" x2="{lx+24}" y2="{yy-3}" stroke="{col}" stroke-width="2"/>')
        parts.append(f'<text x="{lx+30}" y="{yy}" fill="{text_col}" font-family="monospace" font-size="9.2">{xml_escape(lbl)}</text>')

    # =========================================================================
    # Panel B: Post-Terras W_64 (Unconditioned Binomial vs Conditional Non-Glide DP)
    # =========================================================================
    px = pxs[1]
    ox, oy, cw, ch = px + 58, py + 42, pw - 78, ph - 98
    parts.append(f'<text x="{px + pw/2:.1f}" y="{py + 22}" fill="{text_col}" font-family="sans-serif" font-size="12.5" font-weight="bold" text-anchor="middle">'
                 + xml_escape("B. Post-Terras W_64 at 10^17: Bulk vs Non-Glide") + "</text>")

    wmin, wmax = 18, 56
    pmin, pmax = 0.0, 0.20

    def sx_b(w): return ox + (w - wmin) / (wmax - wmin) * cw
    def sy_b(p): return oy + ch - (p - pmin) / (pmax - pmin) * ch

    for pv in [0.0, 0.05, 0.10, 0.15, 0.20]:
        yy = sy_b(pv)
        parts.append(f'<line x1="{ox:.1f}" y1="{yy:.1f}" x2="{ox+cw:.1f}" y2="{yy:.1f}" stroke="#21262d" stroke-width="1"/>')
        parts.append(f'<text x="{ox-6:.1f}" y="{yy+4:.1f}" fill="{muted}" font-family="monospace" font-size="9.5" text-anchor="end">{pv:.2f}</text>')
    for wv in [20, 28, 32, 41, 48, 56]:
        xx = sx_b(wv)
        is_cut = (wv == 41)
        col = yellow if is_cut else "#21262d"
        dash = ' stroke-dasharray="3,3"' if is_cut else ""
        parts.append(f'<line x1="{xx:.1f}" y1="{oy:.1f}" x2="{xx:.1f}" y2="{oy+ch:.1f}" stroke="{col}" stroke-width="1"{dash}/>')
        parts.append(f'<text x="{xx:.1f}" y="{oy+ch+15:.1f}" fill="{yellow if is_cut else muted}" font-family="monospace" font-size="9.5" text-anchor="middle">{wv}</text>')

    parts.append(f'<line x1="{ox}" y1="{oy}" x2="{ox}" y2="{oy+ch}" stroke="{muted}" stroke-width="1"/>')
    parts.append(f'<line x1="{ox}" y1="{oy+ch}" x2="{ox+cw}" y2="{oy+ch}" stroke="{muted}" stroke-width="1"/>')
    parts.append(f'<text x="{ox+cw/2:.1f}" y="{oy+ch+34:.1f}" fill="{muted}" font-family="sans-serif" font-size="11" text-anchor="middle">Odd steps W_64 (dashed: 64*log3(2)=40.4)</text>')
    parts.append(f'<text x="{px+14}" y="{oy+ch/2:.1f}" fill="{muted}" font-family="sans-serif" font-size="11" text-anchor="middle" transform="rotate(-90 {px+14} {oy+ch/2:.1f})">Probability P(W_64 = w)</text>')

    bin64 = exact_binomial_probs(64)
    w64_emp = terras_w["TERRAS_W64"]
    tot64 = sum(w64_emp)
    w64_ng = terras_w["TERRAS_W64_NG"]
    tot64_ng = sum(w64_ng)
    _, dp64_ng = ng_dp[64]

    # Exact curves (cyan Binomial, green DP non-glide) + Empirical dots (orange, purple)
    b_pts = [(sx_b(w), sy_b(bin64[w])) for w in range(wmin, wmax + 1)]
    ng_pts = [(sx_b(w), sy_b(dp64_ng[w])) for w in range(40, wmax + 1)]
    parts.append(f'<polyline fill="none" stroke="{cyan}" stroke-width="1.8" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in b_pts) + '"/>')
    parts.append(f'<polyline fill="none" stroke="{green}" stroke-width="1.8" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in ng_pts) + '"/>')
    for w in range(wmin, wmax + 1):
        p_e = w64_emp[w] / tot64
        if p_e > 0.0005:
            parts.append(f'<circle cx="{sx_b(w):.1f}" cy="{sy_b(min(pmax, p_e)):.1f}" r="2.2" fill="{orange}"/>')
        p_ng = w64_ng[w] / tot64_ng
        if p_ng > 0.0005:
            parts.append(f'<circle cx="{sx_b(w):.1f}" cy="{sy_b(min(pmax, p_ng)):.1f}" r="2.2" fill="{purple}"/>')

    lx, ly = ox + 8, oy + 8
    parts.append(f'<rect x="{lx}" y="{ly}" width="176" height="72" rx="4" fill="#0d1117" fill-opacity="0.88" stroke="{border}" stroke-width="1"/>')
    for idx, (col, lbl) in enumerate([
        (cyan, "Exact Bin(64, 1/2)"),
        (orange, "10^17 all (300k)"),
        (green, "Exact DP no-glide"),
        (purple, "10^17 no-glide"),
    ]):
        yy = ly + 15 + idx * 16
        parts.append(f'<line x1="{lx+8}" y1="{yy-3}" x2="{lx+24}" y2="{yy-3}" stroke="{col}" stroke-width="2"/>')
        parts.append(f'<text x="{lx+30}" y="{yy}" fill="{text_col}" font-family="monospace" font-size="9.2">{xml_escape(lbl)}</text>')

    # =========================================================================
    # Panel C: Exact 3n-1 Reverse-Tree Prefactor Shares c_i / sum(c) vs Forward Basins
    # =========================================================================
    px = pxs[2]
    ox, oy, cw, ch = px + 58, py + 42, pw - 78, ph - 98
    parts.append(f'<text x="{px + pw/2:.1f}" y="{py + 22}" fill="{text_col}" font-family="sans-serif" font-size="12.5" font-weight="bold" text-anchor="middle">'
                 + xml_escape("C. 3n-1 Reverse-Tree Basin Shares (d=10..54)") + "</text>")

    dmin, dmax = 10, 54
    smin, smax = 0.0, 0.70

    def sx_c(d): return ox + (d - dmin) / (dmax - dmin) * cw
    def sy_c(s): return oy + ch - (s - smin) / (smax - smin) * ch

    for sv in [0.0, 0.2, 0.4, 0.6]:
        yy = sy_c(sv)
        parts.append(f'<line x1="{ox:.1f}" y1="{yy:.1f}" x2="{ox+cw:.1f}" y2="{yy:.1f}" stroke="#21262d" stroke-width="1"/>')
        parts.append(f'<text x="{ox-6:.1f}" y="{yy+4:.1f}" fill="{muted}" font-family="monospace" font-size="9.5" text-anchor="end">{sv*100:.0f}%</text>')
    for dv in [10, 20, 30, 40, 50, 54]:
        xx = sx_c(dv)
        parts.append(f'<line x1="{xx:.1f}" y1="{oy:.1f}" x2="{xx:.1f}" y2="{oy+ch:.1f}" stroke="#21262d" stroke-width="1"/>')
        parts.append(f'<text x="{xx:.1f}" y="{oy+ch+15:.1f}" fill="{muted}" font-family="monospace" font-size="10" text-anchor="middle">{dv}</text>')

    parts.append(f'<line x1="{ox}" y1="{oy}" x2="{ox}" y2="{oy+ch}" stroke="{muted}" stroke-width="1"/>')
    parts.append(f'<line x1="{ox}" y1="{oy+ch}" x2="{ox+cw}" y2="{oy+ch}" stroke="{muted}" stroke-width="1"/>')
    parts.append(f'<text x="{ox+cw/2:.1f}" y="{oy+ch+34:.1f}" fill="{muted}" font-family="sans-serif" font-size="11" text-anchor="middle">Compressed reverse-tree depth d</text>')
    parts.append(f'<text x="{px+14}" y="{oy+ch/2:.1f}" fill="{muted}" font-family="sans-serif" font-size="11" text-anchor="middle" transform="rotate(-90 {px+14} {oy+ch/2:.1f})">Tree-level share L_i(d) / sum L_j(d)</text>')

    for seed, col in [(1, cyan), (5, orange), (17, green)]:
        pts = []
        for d in range(dmin, dmax + 1):
            tot_d = sum(m3_trees[s][d]["total"] for s in (1, 5, 17))
            sh = m3_trees[seed][d]["total"] / tot_d
            pts.append((sx_c(d), sy_c(min(smax, sh))))
        parts.append(f'<polyline fill="none" stroke="{col}" stroke-width="2" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts) + '"/>')

    lx, ly = ox + cw - 172, oy + 8
    parts.append(f'<rect x="{lx}" y="{ly}" width="166" height="56" rx="4" fill="#0d1117" fill-opacity="0.88" stroke="{border}" stroke-width="1"/>')
    for idx, (col, lbl) in enumerate([
        (cyan, "Basin 1 (1-cycle)"),
        (orange, "Basin 5 (3-cycle)"),
        (green, "Basin 17 (18-cycle)"),
    ]):
        yy = ly + 15 + idx * 16
        parts.append(f'<line x1="{lx+8}" y1="{yy-3}" x2="{lx+24}" y2="{yy-3}" stroke="{col}" stroke-width="2"/>')
        parts.append(f'<text x="{lx+30}" y="{yy}" fill="{text_col}" font-family="monospace" font-size="9.5">{xml_escape(lbl)}</text>')

    parts.append("</svg>")
    svg_str = "\n".join(parts)
    ET.fromstring(svg_str)
    with open(OUT_SVG, "w", encoding="utf-8") as f:
        f.write(svg_str)


def main():
    fft_meta, autocorr, fft_dyadic, terras_meta, terras_w, m3_trees = parse_raw(RAW_CSV)

    # =========================================================================
    # PILLAR 1: DYADIC FFT SPECTRUM & 2-ADIC AUTOCORRELATION COMB
    # =========================================================================
    print("=" * 100)
    print("PILLAR 1: EXACT RADIX-2 FFT DYADIC POWER SPECTRUM & 2-ADIC AUTOCORRELATION COMB (M = 65,536 ODDS)")
    print("=" * 100)
    for N0 in [1000000001, 1000000000000001]:
        fm = fft_meta[N0]
        print(f"\n  Start N0 = {N0:,} (M={fm['M']:,}, mean K={fm['mean']:.3f}, var K={fm['var']:.2f}):")
        # Group autocorrelation by v2(h)
        by_v2 = {}
        for h, v2h, rho in autocorr[N0]:
            by_v2.setdefault(v2h, []).append(rho)
        print("  Spatial Autocorrelation rho(h) stratified by v2(h) over h = 1..256:")
        for v2h in sorted(by_v2.keys()):
            vals = by_v2[v2h]
            print(f"    v2(h) = {v2h} (n={len(vals):3d} lags): mean rho = {sum(vals)/len(vals):+.6f}")
        print("  Exact Dyadic FFT Mean Normalized PSD (white noise = 1.0000):")
        print(f"    {'r':>3s} {'#bins':>7s} {'Mean PSD':>12s} {'Energy %':>10s}")
        for r, cnt, mpsd, efrac in fft_dyadic[N0]:
            if r in (1, 2, 3, 4, 5, 6, 8, 10, 12, 14, 16):
                print(f"    {r:3d} {cnt:7,d} {mpsd:12.4f} {efrac*100:9.3f}%")

    # =========================================================================
    # PILLAR 2: POST-TERRAS (k > log2 N) PARITY-VECTOR HAMMING WEIGHTS
    # =========================================================================
    print("\n" + "=" * 100)
    print(f"PILLAR 2: POST-TERRAS PARITY-VECTOR HAMMING WEIGHTS AT 10^17 (N={terras_meta[0]:,}, samples={terras_meta[1]:,}, hit1={terras_meta[2]})")
    print("=" * 100)
    print(f"{'k':>4s} {'Exact Mean':>11s} {'Emp Mean':>11s} {'Exact Var':>10s} {'Emp Var':>10s} {'TV':>10s} {'chi2':>9s} {'df':>4s} {'z_chi2':>8s}")
    for k in [16, 32, 64, 128]:
        obs = terras_w[f"TERRAS_W{k}"]
        probs = exact_binomial_probs(k)
        _, tv, chi2, df, z, mo, vo = chi2_and_tv(obs, probs)
        print(f"{k:4d} {k/2:11.5f} {mo:11.5f} {k/4:10.5f} {vo:10.5f} {tv:10.6f} {chi2:9.2f} {df:4d} {z:+8.2f}")

    ng_dp = exact_noglide_weight_dp(64)
    print("\nConditional Non-Glide Hamming Weight W_k (Given T^j(n) > n for all j <= k) vs Exact Terras-Everett DP:")
    for k in [32, 64]:
        surv_dp, probs_dp = ng_dp[k]
        obs_ng = terras_w[f"TERRAS_W{k}_NG"]
        tot_ng, tv, chi2, df, z, mo, vo = chi2_and_tv(obs_ng, probs_dp)
        mean_dp = sum(w * p for w, p in enumerate(probs_dp))
        surv_emp = tot_ng / terras_meta[1]
        print(f"  k={k:2d}: P(no glide) emp={surv_emp:.6f} vs DP={surv_dp:.6f} | E[W_k|NG] emp={mo:.5f} vs DP={mean_dp:.5f} | TV={tv:.5f}, chi2={chi2:.2f} (df={df}, z={z:+.2f})")

    # =========================================================================
    # PILLAR 3: ALL THREE 3n-1 COMPRESSED REVERSE TREES (d = 0..54)
    # =========================================================================
    print("\n" + "=" * 100)
    print("PILLAR 3: EXACT ZERO-SAMPLING 3n-1 COMPRESSED REVERSE TREES (BASINS 1, 5, 17; d = 0..54)")
    print(f"Exact BRW Theory: lambda_1 = 4/3 (1.33333333), mu_rev = {MU_REV:.8f}, sigma2_rev = {SIGMA2_REV:.8f}")
    print("=" * 100)
    tot_all_54 = sum(m3_trees[s][54]["total"] for s in (1, 5, 17))
    tot_nodes_all = sum(r["total"] for s in (1, 5, 17) for r in m3_trees[s])
    print(f"Total exact nodes enumerated across all 3 basins (d=0..54): {tot_nodes_all:,} (at d=54: {tot_all_54:,})")
    print(f"{'Basin':>8s} {'CycLen':>7s} {'L(54)':>11s} {'L(54)/L(53)':>12s} {'c_i=L/(4/3)^54':>15s} {'Tree Share':>11s} {'OLS mu_rev':>11s} {'OLS sig2':>10s}")
    ds = list(range(35, 55))
    md = sum(ds) / len(ds)
    sdd = sum((d - md) ** 2 for d in ds)
    for seed in [1, 5, 17]:
        tr = m3_trees[seed]
        r54 = tr[54]
        r53 = tr[53]
        pref = r54["total"] / ((4.0 / 3.0) ** 54)
        sh = r54["total"] / tot_all_54
        ys_m = [tr[d]["mean_ln"] for d in ds]
        ys_v = [tr[d]["var_ln"] for d in ds]
        mm = sum(ys_m) / len(ds)
        mv = sum(ys_v) / len(ds)
        sl_m = sum((d - md) * (y - mm) for d, y in zip(ds, ys_m)) / sdd
        sl_v = sum((d - md) * (y - mv) for d, y in zip(ds, ys_v)) / sdd
        print(f"Basin {seed:<2d} {tr[0]['total']:7d} {r54['total']:11,d} {r54['total']/r53['total']:12.8f} {pref:15.8f} {sh*100:10.3f}% {sl_m:11.6f} {sl_v:10.6f}")

    build_svg(fft_dyadic, autocorr, terras_w, ng_dp, m3_trees)
    print(f"\nWrote validated SVG figure to {OUT_SVG}")


if __name__ == "__main__":
    main()
