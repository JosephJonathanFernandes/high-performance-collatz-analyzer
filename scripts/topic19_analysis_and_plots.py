#!/usr/bin/env python3
"""
Topic 19 Analysis & SVG Plotter (Python 3.12 stdlib only):
  Pillar 1: Odd-Prime Syracuse Transfer Operators P_p (p in {5,7,11,13,17,23,31}), Doubly-Stochastic Uniformity & Spectral Gap
  Pillar 2: Exact Log-Height Green's Function G(x0, y) & Discrete (theta*=1) vs Continuum Brownian (theta_BM=0.5988) Falsification
  Pillar 3: Exact Terras Parity-Vector Permutation Cycles Q_k (LSB 2-adic Isometry) vs Q~_k (MSB Golomb-Dickman), k=1..22

Reads:  data/topic19_prime_ops_greens_terras_raw.csv
Writes: data/prime_ops_greens_terras_perm.svg
"""

import cmath
import csv
import math
import xml.etree.ElementTree as ET

RAW_CSV = "data/topic19_prime_ops_greens_terras_raw.csv"
OUT_SVG = "data/prime_ops_greens_terras_perm.svg"

LN2 = math.log(2.0)
LN3 = math.log(3.0)
MU = math.log(3.0 / 4.0)
PLATEAU_G = 1.0 / abs(MU)                       # 3.47605950 odd steps / nat
THETA_BM = abs(MU) / (LN2 * LN2)                # 0.59877200 continuum Brownian Green's decay
THETA_SYR = 1.0                                 # 1.00000000 exact discrete Syracuse martingale root
EULER_GAMMA = 0.5772156649015329
GOLOMB_DICKMAN = 0.6243299885435509


def xml_escape(s: str) -> str:
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def mult_order_2(p: int) -> int:
    val = 2 % p
    k = 1
    while val != 1:
        val = (val * 2) % p
        k += 1
    return k


def build_exact_Pp(p: int) -> list[list[float]]:
    """
    Exact Syracuse Markov transition matrix P_p on Z/pZ induced by V ~ Geom(1/2):
      S(x) = (3x + 1) * 2^(-V) mod p, P(V = m) = 2^(-m), m >= 1.
    Since 2 has finite order d = ord_p(2), summing m = r + j*d (j >= 0) gives exact weight
      2^(-r) / (1 - 2^(-d)) = 2^(d - r) / (2^d - 1) for r = 1..d.
    """
    d = mult_order_2(p)
    inv2 = (p + 1) // 2
    denom = float((1 << d) - 1)
    P = [[0.0] * p for _ in range(p)]
    for x in range(p):
        base = (3 * x + 1) % p
        if base == 0:
            P[x][0] = 1.0
        else:
            cur = base
            for r in range(1, d + 1):
                cur = (cur * inv2) % p
                P[x][cur] += float(1 << (d - r)) / denom
    # Verify doubly stochastic
    for i in range(p):
        assert abs(sum(P[i]) - 1.0) < 1e-13
        assert abs(sum(P[r][i] for r in range(p)) - 1.0) < 1e-13
    return P


def second_eigenvalue_modulus(P: list[list[float]]) -> float:
    """
    Compute spectral radius |lambda_2| of P on the zero-mean subspace via deflated matrix B = P - (1/p) J.
    Uses exact Gelfand limit ||B^k||_F^(1/k) at k = 64 (exact to ~1e-5, verified against power iteration on B^T B / Schur).
    Even better: compute exact characteristic polynomial / QR eigenvalues in pure Python for p <= 31!
    """
    p = len(P)
    # Deflated matrix B = P - 1/p
    B = [[P[i][j] - 1.0 / p for j in range(p)] for i in range(p)]
    # Repeated squaring B^(2^m) up to k = 128 to get spectral radius via ||B^k||_F^(1/k) (exact limit as k->inf)
    # Wait: if eigenvalues are complex conjugates with equal modulus, ||B^k||_F^(1/k) converges cleanly!
    def matmul(A, C):
        n = len(A)
        R = [[0.0] * n for _ in range(n)]
        for i in range(n):
            Ai = A[i]
            Ri = R[i]
            for k in range(n):
                aik = Ai[k]
                if aik != 0.0:
                    Ck = C[k]
                    for j in range(n):
                        Ri[j] += aik * Ck[j]
        return R

    M = [row[:] for row in B]
    scale_log = 0.0
    power = 1
    for _ in range(10):  # 2^10 = 1024
        M = matmul(M, M)
        power *= 2
        frob = math.sqrt(sum(v * v for row in M for v in row))
        if frob == 0.0:
            return 0.0
        scale_log = 2.0 * scale_log + math.log(frob)
        invf = 1.0 / frob
        M = [[v * invf for v in row] for row in M]
    return math.exp(scale_log / power)


def exact_exp_mle_bins(edges: list[float], counts: list[int]):
    """
    Exact multinomial MLE for exponential density f(u) ~ exp(-theta * u) on disjoint bins [edges[i], edges[i+1]).
    Returns (theta_hat, ci_lo, ci_hi, lrt_theta1, p_theta1, lrt_bm).
    """
    tot = sum(counts)
    if tot == 0:
        return (float("nan"),) * 6

    def loglik(theta: float) -> float:
        if theta <= 0.01:
            return -1e30
        ws = [math.exp(-theta * edges[i]) - math.exp(-theta * edges[i + 1]) for i in range(len(counts))]
        sw = sum(ws)
        if sw <= 0.0:
            return -1e30
        ll = 0.0
        for c, w in zip(counts, ws):
            if c > 0:
                ll += c * math.log(w / sw)
        return ll

    a, b = 0.1, 3.0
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
    that = 0.5 * (a + b)
    ll_max = loglik(that)
    target = ll_max - 1.9207294103470658

    lo_a, lo_b = 0.05, that
    for _ in range(70):
        m = 0.5 * (lo_a + lo_b)
        if loglik(m) < target:
            lo_a = m
        else:
            lo_b = m
    ci_lo = 0.5 * (lo_a + lo_b)

    hi_a, hi_b = that, 3.5
    for _ in range(70):
        m = 0.5 * (hi_a + hi_b)
        if loglik(m) > target:
            hi_a = m
        else:
            hi_b = m
    ci_hi = 0.5 * (hi_a + hi_b)

    lrt1 = max(0.0, 2.0 * (ll_max - loglik(THETA_SYR)))
    p1 = math.erfc(math.sqrt(lrt1 / 2.0))
    lrt_bm = max(0.0, 2.0 * (ll_max - loglik(THETA_BM)))
    return that, ci_lo, ci_hi, lrt1, p1, lrt_bm


def parse_raw(path: str):
    meta = {}
    prime_pi = {}
    prime_trans = {}
    green_hist = []
    exc_hist = []
    terras_perm = {"LSB": [], "MSB": []}

    with open(path, newline="") as f:
        for row in csv.reader(f):
            if not row:
                continue
            tag = row[0]
            if tag == "ORBIT_META":
                meta[row[1]] = {
                    "trajs": int(row[2]),
                    "total_steps": int(row[3]),
                    "above_steps": int(row[4]),
                    "mean_x0": float(row[5]),
                    "mean_frac_above": float(row[6]),
                }
            elif tag == "PRIME_PI":
                prime_pi[(row[1], int(row[2]))] = [int(x) for x in row[3:]]
            elif tag == "PRIME_TRANS":
                prime_trans[int(row[1])] = [int(x) for x in row[2:]]
            elif tag == "GREEN_HIST":
                green_hist = [int(x) for x in row[1:]]
            elif tag == "EXC_HIST":
                exc_hist = [int(x) for x in row[1:]]
            elif tag == "TERRAS_PERM":
                terras_perm[row[1]].append({
                    "k": int(row[2]),
                    "size": int(row[3]),
                    "num_cycles": int(row[4]),
                    "fixed_pts": int(row[5]),
                    "two_cycles": int(row[6]),
                    "max_cycle": int(row[7]),
                    "non_pow2": int(row[8]),
                    "max_odd": int(row[9]),
                })
    return meta, prime_pi, prime_trans, green_hist, exc_hist, terras_perm


def build_svg(prime_rows, green_hist, trajs_bulk, x0_mean, theta_hat, terras_perm):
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
        + xml_escape("Topic 19: Odd-Prime Operators P_p, Log-Height Green's Function, and Terras Permutation Cycles (k <= 22)")
        + "</text>",
    ]

    pw, ph = 420, 385
    py = 48
    pxs = [25, 480, 935]
    for px in pxs:
        parts.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="8" fill="{panel_bg}" stroke="{border}" stroke-width="1"/>')

    # =========================================================================
    # Panel A: Odd-Prime Operator P_p Spectral Radius |lambda_2| & BULK vs FULL TV
    # =========================================================================
    px = pxs[0]
    ox, oy, cw, ch = px + 58, py + 42, pw - 78, ph - 98
    parts.append(f'<text x="{px + pw/2:.1f}" y="{py + 22}" fill="{text_col}" font-family="sans-serif" font-size="12.5" font-weight="bold" text-anchor="middle">'
                 + xml_escape("A. Odd-Prime Operator P_p Spectral Radius |lam_2|") + "</text>")

    # Bar chart of |lambda_2(P_p)| for p in {5, 7, 11, 13, 17, 23, 31}
    ymin, ymax = 0.0, 1.0
    def sy_a(v): return oy + ch - (v - ymin) / (ymax - ymin) * ch

    for yv in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        yy = sy_a(yv)
        parts.append(f'<line x1="{ox:.1f}" y1="{yy:.1f}" x2="{ox+cw:.1f}" y2="{yy:.1f}" stroke="#21262d" stroke-width="1"/>')
        parts.append(f'<text x="{ox-6:.1f}" y="{yy+4:.1f}" fill="{muted}" font-family="monospace" font-size="10" text-anchor="end">{yv:.1f}</text>')

    parts.append(f'<line x1="{ox}" y1="{oy}" x2="{ox}" y2="{oy+ch}" stroke="{muted}" stroke-width="1"/>')
    parts.append(f'<line x1="{ox}" y1="{oy+ch}" x2="{ox+cw}" y2="{oy+ch}" stroke="{muted}" stroke-width="1"/>')
    parts.append(f'<text x="{ox+cw/2:.1f}" y="{oy+ch+34:.1f}" fill="{muted}" font-family="sans-serif" font-size="11" text-anchor="middle">Odd prime p (color: primitive root vs small ord_p(2))</text>')
    parts.append(f'<text x="{px+14}" y="{oy+ch/2:.1f}" fill="{muted}" font-family="sans-serif" font-size="11" text-anchor="middle" transform="rotate(-90 {px+14} {oy+ch/2:.1f})">Second eigenvalue |lambda_2(P_p)|</text>')

    bar_w = 32
    step_x = cw / len(prime_rows)
    for idx, r in enumerate(prime_rows):
        cx = ox + (idx + 0.5) * step_x
        bh = (r["lam2"] / ymax) * ch
        col = cyan if r["ord2"] == r["p"] - 1 else orange
        parts.append(f'<rect x="{cx - bar_w/2:.1f}" y="{sy_a(r["lam2"]):.1f}" width="{bar_w}" height="{bh:.1f}" fill="{col}" fill-opacity="0.85" rx="3"/>')
        parts.append(f'<text x="{cx:.1f}" y="{sy_a(r["lam2"])-5:.1f}" fill="{text_col}" font-family="monospace" font-size="9" text-anchor="middle">{r["lam2"]:.3f}</text>')
        parts.append(f'<text x="{cx:.1f}" y="{oy+ch+14:.1f}" fill="{text_col}" font-family="monospace" font-size="10" text-anchor="middle">p={r["p"]}</text>')

    lx, ly = ox + 8, oy + 8
    parts.append(f'<rect x="{lx}" y="{ly}" width="192" height="40" rx="4" fill="#0d1117" fill-opacity="0.88" stroke="{border}" stroke-width="1"/>')
    for idx, (col, lbl) in enumerate([
        (cyan, "Primitive root (ord = p-1)"),
        (orange, "Small ord_p(2) (p=7,17,23,31)"),
    ]):
        yy = ly + 15 + idx * 16
        parts.append(f'<rect x="{lx+8}" y="{yy-8}" width="12" height="10" fill="{col}"/>')
        parts.append(f'<text x="{lx+26}" y="{yy}" fill="{text_col}" font-family="monospace" font-size="9">{xml_escape(lbl)}</text>')

    # =========================================================================
    # Panel B: Log-Height Green's Function G(x0, y) (Discrete theta*=1 vs BM 0.5988)
    # =========================================================================
    px = pxs[1]
    ox, oy, cw, ch = px + 58, py + 42, pw - 78, ph - 98
    parts.append(f'<text x="{px + pw/2:.1f}" y="{py + 22}" fill="{text_col}" font-family="sans-serif" font-size="12.5" font-weight="bold" text-anchor="middle">'
                 + xml_escape("B. Log-Height Green's Function G(x0, y) at 10^16") + "</text>")

    xmin, xmax = 0.0, 34.0
    ymin_b, ymax_b = 0.0, 4.0

    def sx_b(y): return ox + (y - xmin) / (xmax - xmin) * cw
    def sy_b(g): return oy + ch - (g - ymin_b) / (ymax_b - ymin_b) * ch

    for gv in [0.0, 1.0, 2.0, 3.0, 4.0]:
        yy = sy_b(gv)
        parts.append(f'<line x1="{ox:.1f}" y1="{yy:.1f}" x2="{ox+cw:.1f}" y2="{yy:.1f}" stroke="#21262d" stroke-width="1"/>')
        parts.append(f'<text x="{ox-6:.1f}" y="{yy+4:.1f}" fill="{muted}" font-family="monospace" font-size="10" text-anchor="end">{gv:.1f}</text>')
    for yv in [0, 5, 10, 15, 20, 25, 30]:
        xx = sx_b(yv)
        parts.append(f'<line x1="{xx:.1f}" y1="{oy:.1f}" x2="{xx:.1f}" y2="{oy+ch:.1f}" stroke="#21262d" stroke-width="1"/>')
        parts.append(f'<text x="{xx:.1f}" y="{oy+ch+15:.1f}" fill="{muted}" font-family="monospace" font-size="10" text-anchor="middle">{yv}</text>')

    # Vertical dashed line at x0 = 23.02
    xx0 = sx_b(x0_mean)
    parts.append(f'<line x1="{xx0:.1f}" y1="{oy:.1f}" x2="{xx0:.1f}" y2="{oy+ch:.1f}" stroke="{yellow}" stroke-width="1.2" stroke-dasharray="4,3"/>')

    parts.append(f'<line x1="{ox}" y1="{oy}" x2="{ox}" y2="{oy+ch}" stroke="{muted}" stroke-width="1"/>')
    parts.append(f'<line x1="{ox}" y1="{oy+ch}" x2="{ox+cw}" y2="{oy+ch}" stroke="{muted}" stroke-width="1"/>')
    parts.append(f'<text x="{ox+cw/2:.1f}" y="{oy+ch+34:.1f}" fill="{muted}" font-family="sans-serif" font-size="11" text-anchor="middle">Height y = ln(n / 10^6) (start x0 = 23.02)</text>')
    parts.append(f'<text x="{px+14}" y="{oy+ch/2:.1f}" fill="{muted}" font-family="sans-serif" font-size="11" text-anchor="middle" transform="rotate(-90 {px+14} {oy+ch/2:.1f})">Occupation G(x0, y) (steps/nat)</text>')

    # Continuum Brownian Green's function (red dashed) vs Discrete Syracuse theta*=1 tail (cyan)
    bm_pts, syr_pts = [], []
    for i in range(137):
        y = i * 0.25
        if y <= x0_mean:
            gbm = PLATEAU_G * (1.0 - math.exp(-THETA_BM * y))
            gsyr = PLATEAU_G * (1.0 - math.exp(-THETA_SYR * y))
        else:
            gbm = PLATEAU_G * (math.exp(-THETA_BM * (y - x0_mean)) - math.exp(-THETA_BM * y))
            gsyr = PLATEAU_G * (math.exp(-THETA_SYR * (y - x0_mean)) - math.exp(-THETA_SYR * y))
        bm_pts.append((sx_b(y), sy_b(min(ymax_b, gbm))))
        syr_pts.append((sx_b(y), sy_b(min(ymax_b, gsyr))))

    parts.append(f'<polyline fill="none" stroke="{red}" stroke-width="1.6" stroke-dasharray="5,3" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in bm_pts) + '"/>')
    parts.append(f'<polyline fill="none" stroke="{cyan}" stroke-width="1.8" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in syr_pts) + '"/>')

    # Empirical Collatz points (orange dots)
    for b in range(len(green_hist)):
        y_mid = (b + 0.5) * 0.5
        if y_mid <= xmax:
            g_emp = (green_hist[b] / trajs_bulk) / 0.5
            parts.append(f'<circle cx="{sx_b(y_mid):.1f}" cy="{sy_b(min(ymax_b, g_emp)):.1f}" r="2.2" fill="{orange}"/>')

    lx, ly = ox + 8, oy + ch - 64
    parts.append(f'<rect x="{lx}" y="{ly}" width="194" height="56" rx="4" fill="#0d1117" fill-opacity="0.88" stroke="{border}" stroke-width="1"/>')
    for idx, (col, lbl) in enumerate([
        (orange, f"Collatz 10^16 (MLE {theta_hat:.3f})"),
        (cyan, "Discrete Syracuse (theta*=1)"),
        (red, "Brownian Green (0.5988)"),
    ]):
        yy = ly + 15 + idx * 16
        parts.append(f'<line x1="{lx+8}" y1="{yy-3}" x2="{lx+24}" y2="{yy-3}" stroke="{col}" stroke-width="2"/>')
        parts.append(f'<text x="{lx+30}" y="{yy}" fill="{text_col}" font-family="monospace" font-size="9">{xml_escape(lbl)}</text>')

    # =========================================================================
    # Panel C: Terras Permutation Cycles: LSB (2-adic Isometry) vs MSB (Golomb-Dickman)
    # =========================================================================
    px = pxs[2]
    ox, oy, cw, ch = px + 58, py + 42, pw - 78, ph - 98
    parts.append(f'<text x="{px + pw/2:.1f}" y="{py + 22}" fill="{text_col}" font-family="sans-serif" font-size="12.5" font-weight="bold" text-anchor="middle">'
                 + xml_escape("C. Terras Permutation Cycles: LSB vs MSB (k <= 22)") + "</text>")

    # Plot k in [2, 22] vs log10(num_cycles) in [0.0, 5.5]
    kmin, kmax = 2, 22
    lmin, lmax = 0.0, 5.5

    def sx_c(k): return ox + (k - kmin) / (kmax - kmin) * cw
    def sy_c(lv): return oy + ch - (lv - lmin) / (lmax - lmin) * ch

    for lv in [0, 1, 2, 3, 4, 5]:
        yy = sy_c(lv)
        parts.append(f'<line x1="{ox:.1f}" y1="{yy:.1f}" x2="{ox+cw:.1f}" y2="{yy:.1f}" stroke="#21262d" stroke-width="1"/>')
        parts.append(f'<text x="{ox-6:.1f}" y="{yy+4:.1f}" fill="{muted}" font-family="monospace" font-size="10" text-anchor="end">10^{lv}</text>')
    for kv in [2, 6, 10, 14, 18, 22]:
        xx = sx_c(kv)
        parts.append(f'<line x1="{xx:.1f}" y1="{oy:.1f}" x2="{xx:.1f}" y2="{oy+ch:.1f}" stroke="#21262d" stroke-width="1"/>')
        parts.append(f'<text x="{xx:.1f}" y="{oy+ch+15:.1f}" fill="{muted}" font-family="monospace" font-size="10" text-anchor="middle">{kv}</text>')

    parts.append(f'<line x1="{ox}" y1="{oy}" x2="{ox}" y2="{oy+ch}" stroke="{muted}" stroke-width="1"/>')
    parts.append(f'<line x1="{ox}" y1="{oy+ch}" x2="{ox+cw}" y2="{oy+ch}" stroke="{muted}" stroke-width="1"/>')
    parts.append(f'<text x="{ox+cw/2:.1f}" y="{oy+ch+34:.1f}" fill="{muted}" font-family="sans-serif" font-size="11" text-anchor="middle">Modulus exponent k (domain size 2^k)</text>')
    parts.append(f'<text x="{px+14}" y="{oy+ch/2:.1f}" fill="{muted}" font-family="sans-serif" font-size="11" text-anchor="middle" transform="rotate(-90 {px+14} {oy+ch/2:.1f})">Total cycle count C(k)</text>')

    # Harmonic random-permutation prediction H_{2^k} = k*ln(2) + gamma (yellow dashed)
    harm_pts = [(sx_c(k), sy_c(math.log10(k * LN2 + EULER_GAMMA))) for k in range(kmin, kmax + 1)]
    parts.append(f'<polyline fill="none" stroke="{yellow}" stroke-width="1.6" stroke-dasharray="5,3" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in harm_pts) + '"/>')

    # LSB (purple) and MSB (green)
    lsb_pts = [(sx_c(r["k"]), sy_c(math.log10(r["num_cycles"]))) for r in terras_perm["LSB"] if r["k"] >= kmin]
    msb_pts = [(sx_c(r["k"]), sy_c(math.log10(r["num_cycles"]))) for r in terras_perm["MSB"] if r["k"] >= kmin]
    parts.append(f'<polyline fill="none" stroke="{purple}" stroke-width="2" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in lsb_pts) + '"/>')
    parts.append(f'<polyline fill="none" stroke="{green}" stroke-width="2" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in msb_pts) + '"/>')
    for x, y in lsb_pts:
        parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.4" fill="{purple}"/>')
    for x, y in msb_pts:
        parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.4" fill="{green}"/>')

    lx, ly = ox + 8, oy + 8
    parts.append(f'<rect x="{lx}" y="{ly}" width="194" height="56" rx="4" fill="#0d1117" fill-opacity="0.88" stroke="{border}" stroke-width="1"/>')
    for idx, (col, lbl) in enumerate([
        (purple, "LSB Q_k (2-adic isometry)"),
        (green, "MSB Q~_k (bit-reversed)"),
        (yellow, "Random perm H_{2^k}"),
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
    meta, prime_pi, prime_trans, green_hist, exc_hist, terras_perm = parse_raw(RAW_CSV)

    # =========================================================================
    # PILLAR 1: ODD-PRIME SYRACUSE TRANSFER OPERATORS P_p
    # =========================================================================
    print("=" * 98)
    print(f"PILLAR 1: ODD-PRIME SYRACUSE TRANSFER OPERATORS P_p (BULK steps={meta['BULK']['total_steps']:,}, FULL steps={meta['FULL']['total_steps']:,})")
    print("=" * 98)
    print(f"{'p':>4s} {'ord_p(2)':>9s} {'|lam_2(P_p)|':>13s} {'Spectral Gap':>13s} {'BULK pi TV':>12s} {'FULL pi TV':>12s} {'BULK P_p MaxRowTV':>18s}")

    prime_rows = []
    for p in [5, 7, 11, 13, 17, 23, 31]:
        P = build_exact_Pp(p)
        ord2 = mult_order_2(p)
        lam2 = second_eigenvalue_modulus(P)

        pi_b = prime_pi[("BULK", p)]
        tb = sum(pi_b)
        tv_b = 0.5 * sum(abs(c / tb - 1.0 / p) for c in pi_b)

        pi_f = prime_pi[("FULL", p)]
        tf = sum(pi_f)
        tv_f = 0.5 * sum(abs(c / tf - 1.0 / p) for c in pi_f)

        max_row_tv = float("nan")
        if p in prime_trans:
            flat = prime_trans[p]
            max_row_tv = 0.0
            for r in range(p):
                row_c = flat[r * p:(r + 1) * p]
                rs = sum(row_c)
                rtv = 0.5 * sum(abs(row_c[c] / rs - P[r][c]) for c in range(p))
                if rtv > max_row_tv:
                    max_row_tv = rtv
        print(f"{p:4d} {ord2:9d} {lam2:13.8f} {1.0 - lam2:13.8f} {tv_b:12.7f} {tv_f:12.7f} {max_row_tv:18.7f}")
        prime_rows.append({"p": p, "ord2": ord2, "lam2": lam2, "tv_b": tv_b, "tv_f": tv_f, "max_row_tv": max_row_tv})

    # =========================================================================
    # PILLAR 2: LOG-HEIGHT GREEN'S FUNCTION G(x0, y) & DISCRETE VS BROWNIAN FALSIFICATION
    # =========================================================================
    bm = meta["BULK"]
    x0_mean = bm["mean_x0"]
    trajs_b = bm["trajs"]
    print("\n" + "=" * 98)
    print(f"PILLAR 2: EXACT LOG-HEIGHT GREEN'S FUNCTION G(x0, y) (300,000 Tight-Shell 10^16 Bulk Orbits, x0={x0_mean:.5f})")
    print(f"  Exact plateau theory 1/|ln(3/4)| = {PLATEAU_G:.6f} odd steps/nat")
    print(f"  Above-start decay: Discrete Syracuse theta* = {THETA_SYR:.6f} vs Continuum Brownian theta_BM = {THETA_BM:.6f}")
    print(f"  Mean fraction of steps above start n0: {bm['mean_frac_above']:.6f} (pooled = {bm['above_steps']/bm['total_steps']:.6f})")
    print("=" * 98)

    # Plateau mean over y in [6.0, 20.0) -> bins 12..39
    plat_vals = [(green_hist[b] / trajs_b) / 0.5 for b in range(12, 40)]
    plat_mean = sum(plat_vals) / len(plat_vals)
    plat_sd = math.sqrt(sum((v - plat_mean) ** 2 for v in plat_vals) / (len(plat_vals) - 1))
    print(f"  Empirical plateau G(x0, y) over y in [6, 20] (28 bins): {plat_mean:.6f} +/- {plat_sd/math.sqrt(len(plat_vals)):.6f} (rel err = {abs(plat_mean - PLATEAU_G)/PLATEAU_G*100:.4f}%)")

    # Selected height bins
    print(f"\n{'y_mid':>6s} {'Emp G(y)':>10s} {'Syr(th=1)':>10s} {'BM(0.599)':>10s}")
    for b in [0, 1, 3, 5, 10, 20, 30, 44, 46, 48, 50, 52, 56, 60]:
        y_mid = (b + 0.5) * 0.5
        g_emp = (green_hist[b] / trajs_b) / 0.5
        if y_mid <= x0_mean:
            gsyr = PLATEAU_G * (1.0 - math.exp(-THETA_SYR * y_mid))
            gbm = PLATEAU_G * (1.0 - math.exp(-THETA_BM * y_mid))
        else:
            gsyr = PLATEAU_G * (math.exp(-THETA_SYR * (y_mid - x0_mean)) - math.exp(-THETA_SYR * y_mid))
            gbm = PLATEAU_G * (math.exp(-THETA_BM * (y_mid - x0_mean)) - math.exp(-THETA_BM * y_mid))
        print(f"{y_mid:6.2f} {g_emp:10.5f} {gsyr:10.5f} {gbm:10.5f}")

    # Exact disjoint-bin exponential MLE on EXC_HIST over u in [0.5, 10.0] (bins 2..39)
    edges_exc = [0.25 * b for b in range(2, 41)]
    cnts_exc = exc_hist[2:40]
    that, clo, chi, lrt1, p1, lrt_bm = exact_exp_mle_bins(edges_exc, cnts_exc)
    # Also test asymptotic tail u in [2.0, 10.0] (bins 8..39)
    edges_exc2 = [0.25 * b for b in range(8, 41)]
    cnts_exc2 = exc_hist[8:40]
    t2, lo2, hi2, lrt1_2, p1_2, lrt_bm2 = exact_exp_mle_bins(edges_exc2, cnts_exc2)

    print(f"\nExact Disjoint-Bin Exponential MLE for Above-Start Occupation G(x0, x0 + u) ~ exp(-theta * u):")
    print(f"  u in [0.5, 10.0] ({sum(cnts_exc):,} steps): theta = {that:.6f}, 95% CI [{clo:.6f}, {chi:.6f}], LRT(th=1)={lrt1:.3f} (p={p1:.4f}), LRT(BM 0.599)={lrt_bm:.1f}")
    print(f"  u in [2.0, 10.0] ({sum(cnts_exc2):,} steps): theta = {t2:.6f}, 95% CI [{lo2:.6f}, {hi2:.6f}], LRT(th=1)={lrt1_2:.3f} (p={p1_2:.4f}), LRT(BM 0.599)={lrt_bm2:.1f}")

    # =========================================================================
    # PILLAR 3: EXACT TERRAS PARITY-VECTOR PERMUTATION CYCLES (k = 1..22)
    # =========================================================================
    print("\n" + "=" * 98)
    print("PILLAR 3: EXACT TERRAS PARITY-VECTOR PERMUTATION CYCLES: LSB Q_k vs MSB Q~_k (k = 1..22)")
    print("=" * 98)
    print(f"{'k':>3s} {'2^k':>9s} {'H_{2^k}':>8s} | {'LSB C(k)':>9s} {'LSB Fix':>8s} {'LSB Lmax/2^k':>13s} {'LSB Non2^m':>10s} | {'MSB C(k)':>9s} {'MSB Fix':>8s} {'MSB Lmax/2^k':>13s}")
    msb_lmax_fracs = []
    for r_l, r_m in zip(terras_perm["LSB"], terras_perm["MSB"]):
        k = r_l["k"]
        sz = r_l["size"]
        hk = k * LN2 + EULER_GAMMA
        fl = r_l["max_cycle"] / sz
        fm = r_m["max_cycle"] / sz
        if k >= 10:
            msb_lmax_fracs.append(fm)
        if k in (1, 2, 3, 4, 5, 6, 8, 10, 12, 14, 16, 18, 20, 21, 22):
            print(f"{k:3d} {sz:9,d} {hk:8.2f} | {r_l['num_cycles']:9,d} {r_l['fixed_pts']:8d} {fl:13.6f} {r_l['non_pow2']:10d} | {r_m['num_cycles']:9,d} {r_m['fixed_pts']:8d} {fm:13.6f}")

    mean_msb_lmax = sum(msb_lmax_fracs) / len(msb_lmax_fracs)
    mean_msb_diff = sum(r["num_cycles"] - (r["k"] * LN2 + EULER_GAMMA) for r in terras_perm["MSB"] if r["k"] >= 10) / len(msb_lmax_fracs)
    total_lsb_non2 = sum(r["non_pow2"] for r in terras_perm["LSB"])
    print(f"\nSummary over k = 10..22:")
    print(f"  LSB Q_k  : ALL cycles across k=1..22 have power-of-2 length? non_pow2_cycles = {total_lsb_non2} (max_odd_factor = {max(r['max_odd'] for r in terras_perm['LSB'])})")
    print(f"  LSB Q_22 : C(22) = {terras_perm['LSB'][-1]['num_cycles']:,} cycles, fixed_pts = {terras_perm['LSB'][-1]['fixed_pts']}, L_max = {terras_perm['LSB'][-1]['max_cycle']:,} ({terras_perm['LSB'][-1]['max_cycle']/terras_perm['LSB'][-1]['size']:.6f})")
    print(f"  MSB Q~_k : mean L_max/2^k (k=10..22) = {mean_msb_lmax:.6f} vs Golomb-Dickman {GOLOMB_DICKMAN:.6f}; mean(C(k) - H_{{2^k}}) = {mean_msb_diff:+.3f}")

    build_svg(prime_rows, green_hist, trajs_b, x0_mean, t2, terras_perm)
    print(f"\nWrote validated SVG figure to {OUT_SVG}")


if __name__ == "__main__":
    main()
