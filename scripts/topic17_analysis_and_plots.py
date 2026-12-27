#!/usr/bin/env python3
"""
Topic 17 Analysis & SVG Plotter (Python 3.12 stdlib only):
  Pillar 1: Information-Theoretic AEP Surprisal, Valuation k-gram Mutual Information & Parity Block Entropy
  Pillar 2: Continued-Fraction Convergents of log2(3), Steiner 1-Cycle Check & Exact Terras-Everett Glide Comb
  Pillar 3: Exact Compressed Collatz Reverse-Tree Enumeration (d=0..62) vs. Transfer-Matrix BRW Theory

Reads:  data/topic17_entropy_diophantine_tree_raw.csv
Writes: data/entropy_diophantine_reverse_tree.svg
"""

import csv
import math
import xml.etree.ElementTree as ET
from decimal import Decimal, getcontext

RAW_CSV = "data/topic17_entropy_diophantine_tree_raw.csv"
OUT_SVG = "data/entropy_diophantine_reverse_tree.svg"

LN2 = math.log(2.0)
LN3 = math.log(3.0)
LOG2_3 = LN3 / LN2


def xml_escape(s: str) -> str:
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def shannon_entropy_bits(counts: list[int]) -> float:
    tot = sum(counts)
    if tot == 0:
        return 0.0
    h = 0.0
    for c in counts:
        if c > 0:
            p = c / tot
            h -= p * math.log2(p)
    return h


def marginalize_parity(hist10: list[int], L: int) -> list[int]:
    """Marginalize 10-bit parity histogram to L-bit suffix (1 <= L <= 10)."""
    bins = 1 << L
    mask = bins - 1
    out = [0] * bins
    for idx, c in enumerate(hist10):
        out[idx & mask] += c
    return out


def compute_exact_geom16_entropy() -> float:
    probs = [2.0 ** (-m) for m in range(1, 16)]
    probs.append(2.0 ** (-15))
    return -sum(p * math.log2(p) for p in probs)


def exact_terras_glide_dp(max_k: int) -> list[float]:
    """
    Exact Terras-Everett Syracuse odd-step glide probability P(K_glide = k) for k = 1..max_k.
    State after k steps: total divisions S = sum_{j=1}^k V_j (V_j ~ Geom(1/2), P(V=m)=2^-m).
    Survival condition after step k: S < ceil(k * log2(3))  (since 3^k / 2^S > 1 iff S < k * log2(3)).
    Glide occurs at step k iff survived steps 1..k-1 and S_k >= ceil(k * log2(3)).
    """
    # Exact threshold T[k] = ceil(k * log2(3)) using exact integer arithmetic: 2^T > 3^k >= 2^(T-1)
    thresh = [0] * (max_k + 1)
    p3 = 1
    for k in range(1, max_k + 1):
        p3 *= 3
        thresh[k] = p3.bit_length()  # smallest T with 2^T > 3^k

    # dp[s] = probability of surviving up to step k-1 with total divisions exactly s
    dp = {0: 1.0}
    probs = [0.0] * (max_k + 1)
    for k in range(1, max_k + 1):
        tk = thresh[k]
        new_dp = {}
        hit_prob = 0.0
        for s, p in dp.items():
            # V_k >= 1: S_k = s + v
            # If s + v >= tk, it hits! Probability that V_k >= max(1, tk - s):
            need = tk - s
            if need <= 1:
                hit_prob += p
            else:
                # Probability V_k >= need is 2^(-(need - 1))
                hit_prob += p * (2.0 ** (-(need - 1)))
                # Surviving values: v = 1 .. need - 1
                w = 0.5
                for v in range(1, need):
                    ns = s + v
                    new_dp[ns] = new_dp.get(ns, 0.0) + p * w
                    w *= 0.5
        probs[k] = hit_prob
        dp = new_dp
    return probs, thresh


def continued_fraction_log2_3(max_q: int = 1000000):
    """Exact continued fraction convergents p/q of log2(3) with q <= max_q using 80-digit Decimal."""
    getcontext().prec = 80
    d2 = Decimal(2).ln()
    d3 = Decimal(3).ln()
    x = d3 / d2

    cf = []
    convergents = []
    p_m2, p_m1 = 0, 1
    q_m2, q_m1 = 1, 0
    rem = x
    for _ in range(60):
        a = int(rem)
        p = a * p_m1 + p_m2
        q = a * q_m1 + q_m2
        if q > max_q:
            break
        cf.append(a)
        lam = abs(Decimal(p) * d2 - Decimal(q) * d3)
        convergents.append((len(cf) - 1, a, p, q, float(lam), (p * d2 > q * d3)))
        p_m2, p_m1 = p_m1, p
        q_m2, q_m1 = q_m1, q
        frac = rem - a
        if frac == 0:
            break
        rem = Decimal(1) / frac
    return cf, convergents


def steiner_1cycle_check(max_k: int = 5000):
    """
    Exact Steiner (1977) 1-cycle equation check for 1 <= K <= max_k:
    A 1-cycle (K ascending odd steps, then L descending even steps, S = K + L)
    satisfies (2^S - 3^K) * n_min = 3^K - 2^K (with n_min odd, K >= 1, S >= ceil(K*log2(3))).
    Actually, for a 1-cycle, 2^S - 3^K must divide 3^K - 2^K with odd quotient h = (3^K - 2^K)/(2^S - 3^K)
    yielding n_min = 2^K * h - 1? Wait: let's check exact Steiner Eq:
    n_0 = 2^K * h - 1 -> after K odd steps (3n+1)/2 -> 3^K * h - 1 -> after L halvings -> (3^K*h - 1)/2^L = 2^K*h - 1
    => (2^(K+L) - 3^K) * h = 2^L - 1!
    Notice for K=1, L=1 (S=2): (4 - 3)*h = 2 - 1 => h = 1 => n_0 = 1 (trivial 1-cycle).
    """
    solutions = []
    p3 = 1
    for K in range(1, max_k + 1):
        p3 *= 3
        S_min = p3.bit_length()  # smallest S with 2^S > 3^K
        # Need (2^S - 3^K) | (2^(S-K) - 1) and 2^S - 3^K <= 2^(S-K) - 1
        # Notice for S >= S_min + 1, 2^S - 3^K > 2^(S-1) >= 2^(S-K) for K >= 1!
        # So only S = S_min (or S_min+1 when K=1) can even have 2^S - 3^K <= 2^(S-K) - 1!
        for S in (S_min, S_min + 1):
            L = S - K
            if L <= 0:
                continue
            denom = (1 << S) - p3
            num = (1 << L) - 1
            if denom > 0 and denom <= num and (num % denom == 0):
                h = num // denom
                if h >= 1 and (h & 1) == 1:
                    n0 = (1 << K) * h - 1
                    solutions.append((K, L, S, h, n0))
    return solutions


def exact_reverse_tree_theory():
    """
    Exact tilted 2x2 transfer matrix eigenvalue for the compressed Collatz reverse tree:
      lambda_1(t) = (1/6)*(2/3)^t + sqrt( (1/36)*(2/3)^(2t) + 4^t + (1/3)*(4/3)^t )
    Returns exact lambda_1(0)=4/3, lambda_2(0)=-1, mu_rev = d/dt ln lambda_1(0),
    and sigma2_rev = d^2/dt^2 ln lambda_1(0) (exact analytical + finite-difference cross-check).
    """
    def ln_lam1(t: float) -> float:
        a = (1.0 / 3.0) * ((2.0 / 3.0) ** t)
        b = (4.0 ** t) + (1.0 / 3.0) * ((4.0 / 3.0) ** t)
        lam = 0.5 * (a + math.sqrt(a * a + 4.0 * b))
        return math.log(lam)

    # Exact closed-form mu_rev = ln(2) - (1/4)*ln(3)
    mu_exact = LN2 - 0.25 * LN3

    # Exact closed-form sigma2_rev via implicit differentiation of F(lam, t) = lam^2 - a(t)*lam - b(t) = 0
    # At t = 0: lam = 4/3, a = 1/3, b = 4/3
    # a' = (1/3)*ln(2/3), a'' = (1/3)*(ln(2/3))^2
    # b' = ln(4) + (1/3)*ln(4/3), b'' = (ln(4))^2 + (1/3)*(ln(4/3))^2
    lam = 4.0 / 3.0
    ap = (1.0 / 3.0) * (LN2 - LN3)
    app = (1.0 / 3.0) * ((LN2 - LN3) ** 2)
    bp = 2.0 * LN2 + (1.0 / 3.0) * (2.0 * LN2 - LN3)
    bpp = (2.0 * LN2) ** 2 + (1.0 / 3.0) * ((2.0 * LN2 - LN3) ** 2)

    lam_p = (ap * lam + bp) / (2.0 * lam - 1.0 / 3.0)
    lam_pp = (app * lam + 2.0 * ap * lam_p + bpp - 2.0 * (lam_p ** 2)) / (2.0 * lam - 1.0 / 3.0)
    sigma2_exact = lam_pp / lam - (lam_p / lam) ** 2

    # 4th-order central-difference numerical cross-check
    h = 1e-3
    mu_num = (-ln_lam1(2 * h) + 8.0 * ln_lam1(h) - 8.0 * ln_lam1(-h) + ln_lam1(-2 * h)) / (12.0 * h)
    sigma2_num = (-ln_lam1(2 * h) + 16.0 * ln_lam1(h) - 30.0 * ln_lam1(0.0) + 16.0 * ln_lam1(-h) - ln_lam1(-2 * h)) / (12.0 * h * h)
    assert abs(mu_exact - mu_num) < 1e-10, (mu_exact, mu_num)
    assert abs(sigma2_exact - sigma2_num) < 1e-9, (sigma2_exact, sigma2_num)

    return 4.0 / 3.0, -1.0, mu_exact, sigma2_exact


def parse_raw_csv(path: str):
    entropy_summary = {}
    entropy_vhist = {}
    entropy_bigram = {}
    entropy_parity = {}
    glide_meta = None
    glide_counts = {}
    reverse_tree = []

    with open(path, newline="") as f:
        for row in csv.reader(f):
            if not row:
                continue
            tag = row[0]
            if tag == "ENTROPY_SUMMARY":
                N = int(row[1])
                mode = row[2]
                entropy_summary[(N, mode)] = {
                    "stop_M": int(row[3]),
                    "n_trajs": int(row[4]),
                    "total_K": int(row[5]),
                    "total_S": int(row[6]),
                    "total_pairs": int(row[7]),
                    "total_pwin": int(row[8]),
                    "v_step": float(row[9]),
                    "v_traj": float(row[10]),
                    "v_traj_se": float(row[11]),
                }
            elif tag == "ENTROPY_VHIST":
                entropy_vhist[(int(row[1]), row[2])] = [int(x) for x in row[3:]]
            elif tag == "ENTROPY_BIGRAM":
                entropy_bigram[(int(row[1]), row[2])] = [int(x) for x in row[3:]]
            elif tag == "ENTROPY_PARITY":
                entropy_parity[(int(row[1]), row[2])] = [int(x) for x in row[3:]]
            elif tag == "GLIDE_META":
                glide_meta = (int(row[1]), int(row[2]), int(row[3]))
            elif tag == "GLIDE_COMB":
                glide_counts[int(row[1])] = int(row[2])
            elif tag == "REVERSE_TREE":
                reverse_tree.append({
                    "d": int(row[1]),
                    "total": int(row[2]),
                    "m0": int(row[3]),
                    "m1": int(row[4]),
                    "m2": int(row[5]),
                    "odd": int(row[6]),
                    "min_n": int(row[7]),
                    "max_n": int(row[8]),
                    "mean_ln": float(row[9]),
                    "var_ln": float(row[10]),
                })
    return entropy_summary, entropy_vhist, entropy_bigram, entropy_parity, glide_meta, glide_counts, reverse_tree


def build_svg(ent_rows, glide_dp, glide_emp, glide_thresh, tree_rows, lam1, mu_rev, sigma2_rev):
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
    red = "#f85149"
    yellow = "#d29922"

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        f'<rect width="{W}" height="{H}" fill="{bg}"/>',
        f'<text x="{W/2:.1f}" y="28" fill="{text_col}" font-family="sans-serif" font-size="16" font-weight="bold" text-anchor="middle">'
        + xml_escape("Topic 17: AEP Surprisal & Parity Entropy, Diophantine Glide Comb, and Exact Reverse-Tree BRW (d <= 62)")
        + "</text>",
    ]

    # Panel geometry
    pw, ph = 420, 385
    py = 48
    pxs = [25, 480, 935]

    for i, px in enumerate(pxs):
        parts.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="8" fill="{panel_bg}" stroke="{border}" stroke-width="1"/>')

    # =========================================================================
    # Panel A: AEP Surprisal Duality (v_step vs v_traj) + Parity H_10/10
    # =========================================================================
    px = pxs[0]
    ox, oy, cw, ch = px + 58, py + 42, pw - 78, ph - 98
    parts.append(f'<text x="{px + pw/2:.1f}" y="{py + 22}" fill="{text_col}" font-family="sans-serif" font-size="12.5" font-weight="bold" text-anchor="middle">'
                 + xml_escape("A. AEP Surprisal Duality (FULL vs BULK M=10^6)") + "</text>")

    # Plot log10(N) in [6, 16] vs v_bar in [1.985, 2.13]
    xmin, xmax = 6.0, 16.0
    ymin, ymax = 1.985, 2.135

    def sx_a(x): return ox + (x - xmin) / (xmax - xmin) * cw
    def sy_a(y): return oy + ch - (y - ymin) / (ymax - ymin) * ch

    # Grid & axes
    for yv in [1.99, 2.00, 2.04, 2.08, 2.12]:
        yy = sy_a(yv)
        col = yellow if abs(yv - 2.0) < 1e-9 else "#21262d"
        dash = ' stroke-dasharray="5,4"' if abs(yv - 2.0) < 1e-9 else ""
        parts.append(f'<line x1="{ox:.1f}" y1="{yy:.1f}" x2="{ox+cw:.1f}" y2="{yy:.1f}" stroke="{col}" stroke-width="1"{dash}/>')
        parts.append(f'<text x="{ox-6:.1f}" y="{yy+4:.1f}" fill="{muted}" font-family="monospace" font-size="10" text-anchor="end">{yv:.2f}</text>')
    for xv in [6, 8, 10, 12, 14, 16]:
        xx = sx_a(xv)
        parts.append(f'<line x1="{xx:.1f}" y1="{oy:.1f}" x2="{xx:.1f}" y2="{oy+ch:.1f}" stroke="#21262d" stroke-width="1"/>')
        parts.append(f'<text x="{xx:.1f}" y="{oy+ch+15:.1f}" fill="{muted}" font-family="monospace" font-size="10" text-anchor="middle">10^{xv}</text>')

    parts.append(f'<line x1="{ox}" y1="{oy}" x2="{ox}" y2="{oy+ch}" stroke="{muted}" stroke-width="1"/>')
    parts.append(f'<line x1="{ox}" y1="{oy+ch}" x2="{ox+cw}" y2="{oy+ch}" stroke="{muted}" stroke-width="1"/>')
    parts.append(f'<text x="{ox+cw/2:.1f}" y="{oy+ch+34:.1f}" fill="{muted}" font-family="sans-serif" font-size="11" text-anchor="middle">Scale N (uniform odd samples)</text>')
    parts.append(f'<text x="{px+14}" y="{oy+ch/2:.1f}" fill="{muted}" font-family="sans-serif" font-size="11" text-anchor="middle" transform="rotate(-90 {px+14} {oy+ch/2:.1f})">'
                 + xml_escape("Surprisal v-bar (bits / odd step)") + "</text>")

    # Series: FULL v_traj (orange), FULL v_step (cyan), BULK v_step (green)
    full_rows = [r for r in ent_rows if r["mode"] == "FULL"]
    bulk_rows = [r for r in ent_rows if r["mode"] == "BULK"]

    def draw_series(rows, key, color, r_pt=3.2):
        pts = [(sx_a(math.log10(r["N"])), sy_a(min(ymax, max(ymin, r[key])))) for r in rows]
        d = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        parts.append(f'<polyline fill="none" stroke="{color}" stroke-width="2" points="{d}"/>')
        for x, y in pts:
            parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r_pt}" fill="{color}"/>')

    draw_series(full_rows, "v_traj", orange)
    draw_series(full_rows, "v_step", cyan)
    draw_series(bulk_rows, "v_step", green)

    # Legend in upper right of Panel A
    lx, ly = ox + cw - 175, oy + 12
    parts.append(f'<rect x="{lx}" y="{ly}" width="168" height="72" rx="4" fill="#0d1117" fill-opacity="0.85" stroke="{border}" stroke-width="1"/>')
    for idx, (col, lbl) in enumerate([
        (orange, "FULL v_traj (above 2)"),
        (green, "BULK v_step (2.000)"),
        (cyan, "FULL v_step (below 2)"),
        (yellow, "AEP limit H_iid = 2.00"),
    ]):
        yy = ly + 15 + idx * 16
        parts.append(f'<line x1="{lx+8}" y1="{yy-3}" x2="{lx+24}" y2="{yy-3}" stroke="{col}" stroke-width="2"/>')
        parts.append(f'<text x="{lx+30}" y="{yy}" fill="{text_col}" font-family="monospace" font-size="9.5">{xml_escape(lbl)}</text>')

    # =========================================================================
    # Panel B: Diophantine Fine-Structure Glide Comb (K = 1..60, DP vs 10M Real 10^16)
    # =========================================================================
    px = pxs[1]
    ox, oy, cw, ch = px + 58, py + 42, pw - 78, ph - 98
    parts.append(f'<text x="{px + pw/2:.1f}" y="{py + 22}" fill="{text_col}" font-family="sans-serif" font-size="12.5" font-weight="bold" text-anchor="middle">'
                 + xml_escape("B. Diophantine Glide Comb (DP vs 10M Odds at 10^16)") + "</text>")

    # Plot K in [1, 60] vs log10(P(K_glide = K)) in [-4.6, -0.2]
    kmin, kmax = 1, 60
    lmin, lmax = -4.6, -0.2

    def sx_b(k): return ox + (k - kmin) / (kmax - kmin) * cw
    def sy_b(lv): return oy + ch - (lv - lmin) / (lmax - lmin) * ch

    for lv in [-4.0, -3.0, -2.0, -1.0]:
        yy = sy_b(lv)
        parts.append(f'<line x1="{ox:.1f}" y1="{yy:.1f}" x2="{ox+cw:.1f}" y2="{yy:.1f}" stroke="#21262d" stroke-width="1"/>')
        parts.append(f'<text x="{ox-6:.1f}" y="{yy+4:.1f}" fill="{muted}" font-family="monospace" font-size="10" text-anchor="end">10^{int(lv)}</text>')
    for kv in [1, 12, 25, 41, 53, 60]:
        xx = sx_b(kv)
        is_conv = kv in (12, 41, 53)
        col = yellow if is_conv else "#21262d"
        dash = ' stroke-dasharray="3,3"' if is_conv else ""
        parts.append(f'<line x1="{xx:.1f}" y1="{oy:.1f}" x2="{xx:.1f}" y2="{oy+ch:.1f}" stroke="{col}" stroke-width="1"{dash}/>')
        parts.append(f'<text x="{xx:.1f}" y="{oy+ch+15:.1f}" fill="{yellow if is_conv else muted}" font-family="monospace" font-size="10" text-anchor="middle">{kv}</text>')

    parts.append(f'<line x1="{ox}" y1="{oy}" x2="{ox}" y2="{oy+ch}" stroke="{muted}" stroke-width="1"/>')
    parts.append(f'<line x1="{ox}" y1="{oy+ch}" x2="{ox+cw}" y2="{oy+ch}" stroke="{muted}" stroke-width="1"/>')
    parts.append(f'<text x="{ox+cw/2:.1f}" y="{oy+ch+34:.1f}" fill="{muted}" font-family="sans-serif" font-size="11" text-anchor="middle">'
                 + xml_escape("Odd glide K (dashed = log2(3) convergents 12, 41, 53)") + "</text>")
    parts.append(f'<text x="{px+14}" y="{oy+ch/2:.1f}" fill="{muted}" font-family="sans-serif" font-size="11" text-anchor="middle" transform="rotate(-90 {px+14} {oy+ch/2:.1f})">P(K_glide = K)</text>')

    # DP curve (cyan line) + Empirical 10^16 points (orange dots)
    dp_pts = []
    emp_pts = []
    for k in range(kmin, kmax + 1):
        if glide_dp[k] > 0:
            dp_pts.append((sx_b(k), sy_b(max(lmin, math.log10(glide_dp[k])))))
        if glide_emp[k] > 0:
            emp_pts.append((sx_b(k), sy_b(max(lmin, math.log10(glide_emp[k])))))

    parts.append(f'<polyline fill="none" stroke="{cyan}" stroke-width="1.6" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in dp_pts) + '"/>')
    for x, y in emp_pts:
        parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.2" fill="{orange}"/>')

    lx, ly = ox + cw - 178, oy + 10
    parts.append(f'<rect x="{lx}" y="{ly}" width="172" height="54" rx="4" fill="#0d1117" fill-opacity="0.85" stroke="{border}" stroke-width="1"/>')
    for idx, (col, lbl) in enumerate([
        (cyan, "Exact Terras DP"),
        (orange, "10M real odds (10^16)"),
        (yellow, "CF convergents q_m"),
    ]):
        yy = ly + 15 + idx * 16
        parts.append(f'<line x1="{lx+8}" y1="{yy-3}" x2="{lx+24}" y2="{yy-3}" stroke="{col}" stroke-width="2"/>')
        parts.append(f'<text x="{lx+30}" y="{yy}" fill="{text_col}" font-family="monospace" font-size="9.5">{xml_escape(lbl)}</text>')

    # =========================================================================
    # Panel C: Exact Reverse-Tree BRW Convergence (d = 10..62)
    # =========================================================================
    px = pxs[2]
    ox, oy, cw, ch = px + 58, py + 42, pw - 78, ph - 98
    parts.append(f'<text x="{px + pw/2:.1f}" y="{py + 22}" fill="{text_col}" font-family="sans-serif" font-size="12.5" font-weight="bold" text-anchor="middle">'
                 + xml_escape("C. Exact Reverse-Tree Growth & Drift (d <= 62)") + "</text>")

    # Plot d in [15, 62] vs relative error |L(d)/L(d-1) - 4/3| and |dE[ln n] - mu_rev| on log10 scale [-5.5, -0.5]
    dmin, dmax = 15, 62
    emin, emax = -5.5, -0.5

    def sx_c(d): return ox + (d - dmin) / (dmax - dmin) * cw
    def sy_c(ev): return oy + ch - (ev - emin) / (emax - emin) * ch

    for ev in [-5, -4, -3, -2, -1]:
        yy = sy_c(ev)
        parts.append(f'<line x1="{ox:.1f}" y1="{yy:.1f}" x2="{ox+cw:.1f}" y2="{yy:.1f}" stroke="#21262d" stroke-width="1"/>')
        parts.append(f'<text x="{ox-6:.1f}" y="{yy+4:.1f}" fill="{muted}" font-family="monospace" font-size="10" text-anchor="end">10^{ev}</text>')
    for dv in [15, 25, 35, 45, 55, 62]:
        xx = sx_c(dv)
        parts.append(f'<line x1="{xx:.1f}" y1="{oy:.1f}" x2="{xx:.1f}" y2="{oy+ch:.1f}" stroke="#21262d" stroke-width="1"/>')
        parts.append(f'<text x="{xx:.1f}" y="{oy+ch+15:.1f}" fill="{muted}" font-family="monospace" font-size="10" text-anchor="middle">{dv}</text>')

    parts.append(f'<line x1="{ox}" y1="{oy}" x2="{ox}" y2="{oy+ch}" stroke="{muted}" stroke-width="1"/>')
    parts.append(f'<line x1="{ox}" y1="{oy+ch}" x2="{ox+cw}" y2="{oy+ch}" stroke="{muted}" stroke-width="1"/>')
    parts.append(f'<text x="{ox+cw/2:.1f}" y="{oy+ch+34:.1f}" fill="{muted}" font-family="sans-serif" font-size="11" text-anchor="middle">Compressed reverse-tree depth d</text>')
    parts.append(f'<text x="{px+14}" y="{oy+ch/2:.1f}" fill="{muted}" font-family="sans-serif" font-size="11" text-anchor="middle" transform="rotate(-90 {px+14} {oy+ch/2:.1f})">Absolute deviation from exact BRW</text>')

    # Theoretical (3/4)^d decay slope reference line
    ref_pts = []
    for d in range(dmin, dmax + 1):
        val = 1.5 * ((0.75) ** d)
        lv = math.log10(val)
        if emin <= lv <= emax:
            ref_pts.append((sx_c(d), sy_c(lv)))
    if ref_pts:
        parts.append(f'<polyline fill="none" stroke="{yellow}" stroke-width="1.4" stroke-dasharray="5,4" points="'
                     + " ".join(f"{x:.1f},{y:.1f}" for x, y in ref_pts) + '"/>')

    # Exact curves from tree_rows
    ratio_pts, mod3_pts, drift_pts = [], [], []
    for i in range(dmin, dmax + 1):
        r = tree_rows[i]
        rp = tree_rows[i - 1]
        err_lam = abs((r["total"] / rp["total"]) - lam1)
        err_mod3 = abs((r["m1"] - r["m2"]) / r["total"])
        err_mu = abs((r["mean_ln"] - rp["mean_ln"]) - mu_rev)
        if err_lam > 0:
            ratio_pts.append((sx_c(i), sy_c(max(emin, min(emax, math.log10(err_lam))))))
        if err_mod3 > 0:
            mod3_pts.append((sx_c(i), sy_c(max(emin, min(emax, math.log10(err_mod3))))))
        if err_mu > 0:
            drift_pts.append((sx_c(i), sy_c(max(emin, min(emax, math.log10(err_mu))))))

    for pts, col in [(ratio_pts, cyan), (mod3_pts, purple), (drift_pts, green)]:
        parts.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.6" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts) + '"/>')

    lx, ly = ox + cw - 196, oy + 10
    parts.append(f'<rect x="{lx}" y="{ly}" width="190" height="72" rx="4" fill="#0d1117" fill-opacity="0.85" stroke="{border}" stroke-width="1"/>')
    for idx, (col, lbl) in enumerate([
        (cyan, "|L(d)/L(d-1) - 4/3|"),
        (purple, "|(b_d - c_d)/L(d)|"),
        (green, "|dE[ln n] - mu_rev|"),
        (yellow, "Spectral gap (3/4)^d"),
    ]):
        yy = ly + 15 + idx * 16
        parts.append(f'<line x1="{lx+8}" y1="{yy-3}" x2="{lx+24}" y2="{yy-3}" stroke="{col}" stroke-width="2"/>')
        parts.append(f'<text x="{lx+30}" y="{yy}" fill="{text_col}" font-family="monospace" font-size="9.5">{xml_escape(lbl)}</text>')

    parts.append("</svg>")
    svg_str = "\n".join(parts)
    ET.fromstring(svg_str)  # strict XML validation before writing
    with open(OUT_SVG, "w", encoding="utf-8") as f:
        f.write(svg_str)


def main():
    ent_sum, ent_v, ent_bi, ent_par, glide_meta, glide_cnt, tree_rows = parse_raw_csv(RAW_CSV)

    # =========================================================================
    # PILLAR 1 REPORT
    # =========================================================================
    h1_geom16 = compute_exact_geom16_entropy()
    print("=" * 96)
    print("PILLAR 1: INFORMATION-THEORETIC AEP SURPRISAL, VALUATION K-GRAMS & PARITY BLOCK ENTROPY")
    print(f"Exact truncated Geom(1/2) 16-bin entropy H1_geom16 = {h1_geom16:.8f} bits (untruncated = 2.00000000)")
    print("=" * 96)
    print(f"{'Scale':>10s} {'Mode':>5s} {'v_step':>10s} {'v_traj':>10s} {'H1(V)':>10s} {'H(V2|V1)':>10s} {'I_raw(b)':>10s} {'I_MM(b)':>10s} {'H10/10':>10s} {'H4/4':>10s}")

    ent_rows = []
    for (N, mode) in sorted(ent_sum.keys()):
        s = ent_sum[(N, mode)]
        vh = ent_v[(N, mode)]
        bi = ent_bi[(N, mode)]
        ph = ent_par[(N, mode)]

        h1 = shannon_entropy_bits(vh)
        h_joint = shannon_entropy_bits(bi)
        # Marginalize bigram rows/cols for exact I(V_t; V_{t+1}) on the exact pair set
        row_m = [sum(bi[r * 16:(r + 1) * 16]) for r in range(16)]
        col_m = [sum(bi[r * 16 + c] for r in range(16)) for c in range(16)]
        h_r = shannon_entropy_bits(row_m)
        h_c = shannon_entropy_bits(col_m)
        mi_raw = max(0.0, h_r + h_c - h_joint)
        h_cond = h_joint - h_r
        # Miller-Madow bias for 16x16 table: ((16-1)*(16-1)) / (2 * N_pairs * ln(2))
        mm_bias = (15.0 * 15.0) / (2.0 * s["total_pairs"] * LN2)
        mi_mm = mi_raw - mm_bias

        h10_rate = shannon_entropy_bits(ph) / 10.0
        h4_rate = shannon_entropy_bits(marginalize_parity(ph, 4)) / 4.0

        print(f"{N:10d} {mode:>5s} {s['v_step']:10.6f} {s['v_traj']:10.6f} {h1:10.6f} {h_cond:10.6f} {mi_raw:10.7f} {mi_mm:10.7f} {h10_rate:10.6f} {h4_rate:10.6f}")
        ent_rows.append({
            "N": N, "mode": mode, "v_step": s["v_step"], "v_traj": s["v_traj"],
            "h1": h1, "h_cond": h_cond, "mi_raw": mi_raw, "mi_mm": mi_mm, "h10_rate": h10_rate,
        })

    # Parity block entropy scaling L = 1..10 at 10^16 (FULL vs BULK)
    print("\nBinary Parity Block Entropy Rate H_L / L at N = 10^16 (FULL vs BULK M=10^6):")
    ph_full16 = ent_par[(10**16, "FULL")]
    ph_bulk16 = ent_par[(10**16, "BULK")]
    for L in range(1, 11):
        rf = shannon_entropy_bits(marginalize_parity(ph_full16, L)) / L
        rb = shannon_entropy_bits(marginalize_parity(ph_bulk16, L)) / L
        print(f"  L={L:2d}:  FULL H_L/L = {rf:.7f}  |  BULK H_L/L = {rb:.7f}  |  Funnel drop = {rb - rf:+.7f} bits/step")

    # =========================================================================
    # PILLAR 2 REPORT
    # =========================================================================
    print("\n" + "=" * 96)
    print("PILLAR 2: DIOPHANTINE LINEAR FORMS, STEINER 1-CYCLE CHECK & EXACT TERRAS-EVERETT GLIDE COMB")
    print("=" * 96)
    cf, convs = continued_fraction_log2_3(max_q=1000000)
    print("Continued fraction of log2(3):", cf)
    print(f"{'m':>3s} {'a_m':>4s} {'p_m (S)':>10s} {'q_m (K)':>10s} {'|S ln2 - K ln3|':>18s} {'Side':>6s}")
    for m, a, p, q, lam, above in convs:
        print(f"{m:3d} {a:4d} {p:10d} {q:10d} {lam:18.10e} {'S>Klg3' if above else 'S<Klg3':>6s}")

    steiner_sols = steiner_1cycle_check(5000)
    print(f"\nExact Steiner (1977) 1-cycle check for 1 <= K <= 5,000: {len(steiner_sols)} solution(s): {steiner_sols}")

    max_k = 700
    dp_probs, thresh = exact_terras_glide_dp(max_k)
    N_glide, n_samp, gt_max = glide_meta
    emp_probs = [0.0] * (max_k + 1)
    for k in range(1, max_k + 1):
        emp_probs[k] = glide_cnt.get(k, 0) / n_samp

    # Total Variation Distance over K = 1..700 + tail
    dp_tail = max(0.0, 1.0 - sum(dp_probs[1:]))
    emp_tail = gt_max / n_samp
    tv = 0.5 * (sum(abs(dp_probs[k] - emp_probs[k]) for k in range(1, max_k + 1)) + abs(dp_tail - emp_tail))

    # Pearson chi^2 over K where expected count >= 20
    chi2 = 0.0
    df = 0
    for k in range(1, max_k + 1):
        exp_c = n_samp * dp_probs[k]
        if exp_c >= 20.0:
            obs_c = glide_cnt.get(k, 0)
            chi2 += ((obs_c - exp_c) ** 2) / exp_c
            df += 1
    z_chi2 = (chi2 - df) / math.sqrt(2.0 * df) if df > 0 else 0.0
    print(f"\nReal 10^16 Glides (N_samples = {n_samp:,}, gt_{max_k} = {gt_max}) vs Exact Terras-Everett DP:")
    print(f"  Total Variation Distance (K=1..{max_k} + tail) = {tv:.7f}")
    print(f"  Pearson chi^2 = {chi2:.2f} on {df} bins (chi^2/df = {chi2/df:.4f}, z = {z_chi2:+.3f})")

    # Sturmian Diophantine comb analysis: Delta_K = T[K] - T[K-1] in {1, 2}
    # Notice: when Delta_K == 2, threshold rises by 2; when Delta_K == 1, threshold rises by 1!
    ratios_d1 = []
    ratios_d2 = []
    zero_dp_ks = []
    for k in range(2, max_k + 1):
        dk = thresh[k] - thresh[k - 1]
        if dp_probs[k] == 0.0:
            zero_dp_ks.append(k)
        if dp_probs[k - 1] > 0.0 and dp_probs[k] > 0.0:
            rat = dp_probs[k] / dp_probs[k - 1]
            if dk == 1:
                ratios_d1.append((k, rat))
            else:
                ratios_d2.append((k, rat))

    print(f"\nSturmian Diophantine Comb (K = 2..{max_k}):")
    print(f"  Exact-zero DP glide steps (P_DP(K) == 0): count = {len(zero_dp_ks)}, first 15 = {zero_dp_ks[:15]}")
    mean_r1 = sum(r for _, r in ratios_d1) / len(ratios_d1)
    mean_r2 = sum(r for _, r in ratios_d2) / len(ratios_d2)
    print(f"  Mean ratio P(K)/P(K-1) when Delta_K = 1 ({len(ratios_d1)} steps): {mean_r1:.6f}")
    print(f"  Mean ratio P(K)/P(K-1) when Delta_K = 2 ({len(ratios_d2)} steps): {mean_r2:.6f}")

    # Check detrended correlation between delta(K) = T[K]*ln(2) - K*ln(3) and log(K^(3/2) * P_DP(K)) for K in [20, 700]
    xs, ys = [], []
    for k in range(20, max_k + 1):
        if dp_probs[k] > 0.0:
            delta_k = thresh[k] * LN2 - k * LN3
            ys.append(math.log((k ** 1.5) * dp_probs[k]))
            xs.append(delta_k)
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    cov = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    vx = sum((x - mx) ** 2 for x in xs)
    vy = sum((y - my) ** 2 for y in ys)
    r_corr = cov / math.sqrt(vx * vy)
    print(f"  Pearson r(delta(K), ln(K^(3/2)*P_DP(K))) over K=20..{max_k} (n={len(xs)}): r = {r_corr:+.6f}")

    print("\nSelected Diophantine Convergent & Neighboring Glide Probabilities:")
    print(f"{'K':>4s} {'T[K]':>5s} {'dT':>3s} {'delta(K)':>10s} {'P_DP(K)':>12s} {'P_emp(K)':>12s} {'Obs':>8s} {'Exp':>9s}")
    for k in [1, 2, 3, 4, 5, 6, 11, 12, 13, 40, 41, 42, 52, 53, 54]:
        dt = thresh[k] - thresh[k - 1]
        dk = thresh[k] * LN2 - k * LN3
        obs = glide_cnt.get(k, 0)
        exp = n_samp * dp_probs[k]
        print(f"{k:4d} {thresh[k]:5d} {dt:3d} {dk:10.6f} {dp_probs[k]:12.7f} {emp_probs[k]:12.7f} {obs:8d} {exp:9.1f}")

    # =========================================================================
    # PILLAR 3 REPORT
    # =========================================================================
    lam1, lam2, mu_rev, sigma2_rev = exact_reverse_tree_theory()
    tot_nodes = sum(r["total"] for r in tree_rows)
    print("\n" + "=" * 96)
    print(f"PILLAR 3: EXACT COMPRESSED REVERSE-TREE ENUMERATION (d = 0..{tree_rows[-1]['d']}, {tot_nodes:,} TOTAL NODES)")
    print(f"Exact Transfer-Matrix BRW Theory:")
    print(f"  lambda_1 = {lam1:.10f} (4/3),  lambda_2 = {lam2:.1f},  spectral ratio |lambda_2/lambda_1| = 0.750000")
    print(f"  mu_rev   = ln(2) - (1/4)ln(3) = {mu_rev:.10f} nats/step")
    print(f"  sigma2_rev = d^2/dt^2 ln lambda_1(0) = {sigma2_rev:.10f} nats^2/step")
    print("=" * 96)
    print(f"{'d':>3s} {'L(d)':>11s} {'L(d)/L(d-1)':>12s} {'L(d)/(4/3)^d':>13s} {'Odd/L':>10s} {'m0/L':>9s} {'m1/L':>9s} {'m2/L':>9s} {'dE[ln n]':>10s} {'dVar':>10s}")
    for d in [10, 20, 30, 40, 50, 55, 58, 59, 60, 61, 62]:
        r = tree_rows[d]
        rp = tree_rows[d - 1]
        rat = r["total"] / rp["total"]
        pref = r["total"] / (lam1 ** d)
        odd_f = r["odd"] / r["total"]
        f0 = r["m0"] / r["total"]
        f1 = r["m1"] / r["total"]
        f2 = r["m2"] / r["total"]
        dmu = r["mean_ln"] - rp["mean_ln"]
        dvar = r["var_ln"] - rp["var_ln"]
        print(f"{d:3d} {r['total']:11,d} {rat:12.8f} {pref:13.8f} {odd_f:10.7f} {f0:9.6f} {f1:9.6f} {f2:9.6f} {dmu:10.6f} {dvar:10.6f}")

    # Linear regression of E[ln n | d] and Var(ln n | d) over d = 40..62
    ds = [r["d"] for r in tree_rows[40:]]
    ys_m = [r["mean_ln"] for r in tree_rows[40:]]
    ys_v = [r["var_ln"] for r in tree_rows[40:]]
    md = sum(ds) / len(ds)
    mm = sum(ys_m) / len(ys_m)
    mv = sum(ys_v) / len(ys_v)
    sdd = sum((d - md) ** 2 for d in ds)
    slope_m = sum((d - md) * (y - mm) for d, y in zip(ds, ys_m)) / sdd
    slope_v = sum((d - md) * (y - mv) for d, y in zip(ds, ys_v)) / sdd
    print(f"\nOLS slopes over exact depths d = 40..62:")
    print(f"  Mean slope  = {slope_m:.8f} vs exact mu_rev     = {mu_rev:.8f} (rel err = {abs(slope_m - mu_rev)/mu_rev*100:.4f}%)")
    print(f"  Var slope   = {slope_v:.8f} vs exact sigma2_rev = {sigma2_rev:.8f} (rel err = {abs(slope_v - sigma2_rev)/sigma2_rev*100:.4f}%)")

    build_svg(ent_rows, dp_probs, emp_probs, thresh, tree_rows, lam1, mu_rev, sigma2_rev)
    print(f"\nWrote validated SVG figure to {OUT_SVG}")


if __name__ == "__main__":
    main()
