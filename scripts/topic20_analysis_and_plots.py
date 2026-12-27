#!/usr/bin/env python3
"""
Topic 20 Analysis & SVG Plotter (Python 3.12 stdlib only):
  Pillar 1: Exact Bivariate (K, S) Covariance & 1/x Correlation-Deficit Law (BULK Overshoot vs FULL +1-Perturbation)
  Pillar 2: Dual Fisher-Tippett-Gnedenko EVT on 5,000 x 200 = 1,000,000 10^16 Orbits (Gumbel M_K vs Frechet M_R)
  Pillar 3: Erdos-Renyi Valuation Runs (L_rise, L_fall) & V_max vs V_max_interior First-Passage Overshoot Asymmetry

Reads:  data/topic20_bivariate_evt_runs_raw.csv
Writes: data/bivariate_evt_erdos_renyi.svg
"""

import csv
import math
import xml.etree.ElementTree as ET

RAW_CSV = "data/topic20_bivariate_evt_runs_raw.csv"
OUT_SVG = "data/bivariate_evt_erdos_renyi.svg"

LN2 = math.log(2.0)
LN3 = math.log(3.0)
LOG2_3 = LN3 / LN2
LOG2_3_SQ = LOG2_3 * LOG2_3
EULER_GAMMA = 0.5772156649015329
PI2_OVER_6 = (math.pi ** 2) / 6.0              # 1.64493407 exact Gumbel variance (scale = 1)
GUMBEL_SKEW = 1.1395470994046486               # exact Gumbel skewness 12*sqrt(6)*zeta(3)/pi^3
GUMBEL_EX_KURT = 2.4000000000000000            # exact Gumbel excess kurtosis 12/5
ER_VMAX_SHIFT = EULER_GAMMA / LN2 + 0.5        # +1.33274618 (since V >= 1, m=0 adds +1)
ER_LRISE_SHIFT = EULER_GAMMA / LN2 - 1.5       # -0.66725382


def xml_escape(s: str) -> str:
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def gumbel_mle(xs: list[float]):
    """Exact MLE for Gumbel(mu, sigma): F(x) = exp(-exp(-(x-mu)/sigma))."""
    n = len(xs)
    mean_x = sum(xs) / n
    sd_x = math.sqrt(sum((x - mean_x) ** 2 for x in xs) / n)
    sig = sd_x * math.sqrt(6.0) / math.pi

    # Newton-Raphson on score equation: sigma = mean_x - sum(x * exp(-x/sigma)) / sum(exp(-x/sigma))
    for _ in range(40):
        # Shift by mean_x for numerical stability
        w_sum = 0.0
        xw_sum = 0.0
        x2w_sum = 0.0
        for x in xs:
            u = (x - mean_x) / sig
            e = math.exp(-u)
            w_sum += e
            xw_sum += (x - mean_x) * e
            x2w_sum += ((x - mean_x) ** 2) * e
        f = sig + xw_sum / w_sum
        # df/dsigma = 1 + (x2w_sum * w_sum - xw_sum^2) / (sig^2 * w_sum^2)
        df = 1.0 + (x2w_sum * w_sum - xw_sum * xw_sum) / (sig * sig * w_sum * w_sum)
        step = f / df
        sig -= step
        if abs(step) < 1e-12:
            break

    w_sum = sum(math.exp(-(x - mean_x) / sig) for x in xs)
    mu = mean_x - sig * math.log(w_sum / n)
    ll = sum(-math.log(sig) - (x - mu) / sig - math.exp(-(x - mu) / sig) for x in xs)
    return mu, sig, ll


def gev_loglik(xs: list[float], mu: float, sig: float, xi: float) -> float:
    if sig <= 1e-9:
        return -1e30
    if abs(xi) < 1e-6:
        ll = 0.0
        inv_s = 1.0 / sig
        ls = math.log(sig)
        for x in xs:
            z = (x - mu) * inv_s
            if z < -50.0:
                return -1e30
            ll += -ls - z - math.exp(-z)
        return ll
    ll = 0.0
    inv_s = 1.0 / sig
    ls = math.log(sig)
    inv_xi = 1.0 / xi
    c1 = 1.0 + inv_xi
    for x in xs:
        t = 1.0 + xi * (x - mu) * inv_s
        if t <= 1e-12:
            return -1e30
        ll += -ls - c1 * math.log(t) - (t ** (-inv_xi))
    return ll


def profile_gev_xi(xs: list[float], xi: float, mu0: float, sig0: float) -> tuple[float, float, float]:
    """Maximize GEV log-likelihood over (mu, sig) at fixed xi via Nelder-Mead simplex."""
    # Simplex of 3 vertices (mu, log_sig)
    p0 = [mu0, math.log(sig0)]
    p1 = [mu0 + 0.05 * sig0, math.log(sig0)]
    p2 = [mu0, math.log(sig0 * 1.05)]
    pts = [p0, p1, p2]
    vals = [-gev_loglik(xs, p[0], math.exp(p[1]), xi) for p in pts]

    for _ in range(120):
        order = sorted(range(3), key=lambda i: vals[i])
        pts = [pts[i] for i in order]
        vals = [vals[i] for i in order]
        if vals[2] - vals[0] < 1e-9:
            break
        cx = 0.5 * (pts[0][0] + pts[1][0])
        cy = 0.5 * (pts[0][1] + pts[1][1])
        xr = [2.0 * cx - pts[2][0], 2.0 * cy - pts[2][1]]
        vr = -gev_loglik(xs, xr[0], math.exp(xr[1]), xi)
        if vals[0] <= vr < vals[1]:
            pts[2], vals[2] = xr, vr
        elif vr < vals[0]:
            xe = [cx + 2.0 * (xr[0] - cx), cy + 2.0 * (xr[1] - cy)]
            ve = -gev_loglik(xs, xe[0], math.exp(xe[1]), xi)
            if ve < vr:
                pts[2], vals[2] = xe, ve
            else:
                pts[2], vals[2] = xr, vr
        else:
            xc = [cx + 0.5 * (pts[2][0] - cx), cy + 0.5 * (pts[2][1] - cy)]
            vc = -gev_loglik(xs, xc[0], math.exp(xc[1]), xi)
            if vc < vals[2]:
                pts[2], vals[2] = xc, vc
            else:
                for i in (1, 2):
                    pts[i] = [0.5 * (pts[0][0] + pts[i][0]), 0.5 * (pts[0][1] + pts[i][1])]
                    vals[i] = -gev_loglik(xs, pts[i][0], math.exp(pts[i][1]), xi)
    return pts[0][0], math.exp(pts[0][1]), -vals[0]


def gev_mle_with_ci(xs: list[float]):
    """Exact profile-likelihood GEV MLE (xi, mu, sig) + 95% CI on xi + LRT(xi=0)."""
    mu_g, sig_g, ll_g = gumbel_mle(xs)

    def prof(xi: float) -> float:
        _, _, ll = profile_gev_xi(xs, xi, mu_g, sig_g)
        return ll

    # Golden-section search for xi in [-0.25, +0.35]
    a, b = -0.25, 0.35
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    c1 = b - gr * (b - a)
    c2 = a + gr * (b - a)
    f1, f2 = prof(c1), prof(c2)
    for _ in range(32):
        if f1 < f2:
            a = c1
            c1 = c2
            f1 = f2
            c2 = a + gr * (b - a)
            f2 = prof(c2)
        else:
            b = c2
            c2 = c1
            f2 = f1
            c1 = b - gr * (b - a)
            f1 = prof(c1)
    xi_hat = 0.5 * (a + b)
    mu_hat, sig_hat, ll_max = profile_gev_xi(xs, xi_hat, mu_g, sig_g)
    lrt0 = max(0.0, 2.0 * (ll_max - ll_g))
    p0 = math.erfc(math.sqrt(lrt0 / 2.0))

    target = ll_max - 1.9207294103470658
    lo_a, lo_b = xi_hat - 0.15, xi_hat
    for _ in range(24):
        m = 0.5 * (lo_a + lo_b)
        if prof(m) < target:
            lo_a = m
        else:
            lo_b = m
    ci_lo = 0.5 * (lo_a + lo_b)

    hi_a, hi_b = xi_hat, xi_hat + 0.15
    for _ in range(24):
        m = 0.5 * (hi_a + hi_b)
        if prof(m) > target:
            hi_a = m
        else:
            hi_b = m
    ci_hi = 0.5 * (hi_a + hi_b)

    return xi_hat, ci_lo, ci_hi, mu_hat, sig_hat, mu_g, sig_g, lrt0, p0


def gumbel_scale_test(xs: list[float], sig0: float = 1.0):
    """Profile LRT testing H0: sigma = sig0 in Gumbel(mu, sigma)."""
    mu_hat, sig_hat, ll_max = gumbel_mle(xs)
    n = len(xs)
    mean_x = sum(xs) / n
    w_sum = sum(math.exp(-(x - mean_x) / sig0) for x in xs)
    mu0 = mean_x - sig0 * math.log(w_sum / n)
    ll0 = sum(-math.log(sig0) - (x - mu0) / sig0 - math.exp(-(x - mu0) / sig0) for x in xs)
    lrt = max(0.0, 2.0 * (ll_max - ll0))
    p = math.erfc(math.sqrt(lrt / 2.0))

    # 95% profile CI on sigma
    target = ll_max - 1.9207294103470658
    def ll_sig(s):
        ws = sum(math.exp(-(x - mean_x) / s) for x in xs)
        m0 = mean_x - s * math.log(ws / n)
        return sum(-math.log(s) - (x - m0) / s - math.exp(-(x - m0) / s) for x in xs)

    la, lb = sig_hat * 0.85, sig_hat
    for _ in range(40):
        m = 0.5 * (la + lb)
        if ll_sig(m) < target:
            la = m
        else:
            lb = m
    ha, hb = sig_hat, sig_hat * 1.15
    for _ in range(40):
        m = 0.5 * (ha + hb)
        if ll_sig(m) > target:
            ha = m
        else:
            hb = m
    return mu_hat, sig_hat, 0.5 * (la + lb), 0.5 * (ha + hb), lrt, p


def moments_skew_kurt(xs: list[float]):
    n = len(xs)
    m = sum(xs) / n
    m2 = sum((x - m) ** 2 for x in xs) / n
    m3 = sum((x - m) ** 3 for x in xs) / n
    m4 = sum((x - m) ** 4 for x in xs) / n
    sd = math.sqrt(m2)
    return m, m2, m3 / (sd ** 3), m4 / (m2 * m2) - 3.0


def parse_raw(path: str):
    biv_rows = []
    max_K = []
    ln_max_R = []
    with open(path, newline="") as f:
        for row in csv.reader(f):
            if not row:
                continue
            if row[0] == "BIV_RUNS":
                biv_rows.append({
                    "N": int(row[1]),
                    "mode": row[2],
                    "n": int(row[3]),
                    "x": float(row[4]),
                    "mK": float(row[5]),
                    "vK": float(row[6]),
                    "mS": float(row[7]),
                    "vS": float(row[8]),
                    "cKS": float(row[9]),
                    "mR": float(row[10]),
                    "vR": float(row[11]),
                    "cKR": float(row[12]),
                    "log2K": float(row[13]),
                    "vmax": float(row[14]),
                    "vmax_int": float(row[15]),
                    "lrise": float(row[16]),
                    "lfall": float(row[17]),
                })
            elif row[0] == "EVT_BLOCK":
                max_K.append(float(row[2]))
                ln_max_R.append(float(row[3]))
    return biv_rows, max_K, ln_max_R


def build_svg(biv_rows, max_K, ln_max_R, mu_K_g, sig_K_g, mu_R_g, sig_R_g):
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
        + xml_escape("Topic 20: Bivariate (K,S) Correlation Deficit, Dual EVT (Gumbel vs Frechet), and Erdos-Renyi Runs")
        + "</text>",
    ]

    pw, ph = 420, 385
    py = 48
    pxs = [25, 480, 935]
    for px in pxs:
        parts.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="8" fill="{panel_bg}" stroke="{border}" stroke-width="1"/>')

    # =========================================================================
    # Panel A: 1 - Corr(K, S) vs Exact 1/x Prediction (BULK vs FULL)
    # =========================================================================
    px = pxs[0]
    ox, oy, cw, ch = px + 58, py + 42, pw - 78, ph - 98
    parts.append(f'<text x="{px + pw/2:.1f}" y="{py + 22}" fill="{text_col}" font-family="sans-serif" font-size="12.5" font-weight="bold" text-anchor="middle">'
                 + xml_escape("A. Bivariate 1 - Corr(K, S) Scaling (BULK vs FULL)") + "</text>")

    xmin, xmax = 4.0, 38.0
    lmin, lmax = -6.5, -2.0

    def sx_a(x): return ox + (x - xmin) / (xmax - xmin) * cw
    def sy_a(lv): return oy + ch - (lv - lmin) / (lmax - lmin) * ch

    for lv in [-6.0, -5.0, -4.0, -3.0, -2.0]:
        yy = sy_a(lv)
        parts.append(f'<line x1="{ox:.1f}" y1="{yy:.1f}" x2="{ox+cw:.1f}" y2="{yy:.1f}" stroke="#21262d" stroke-width="1"/>')
        parts.append(f'<text x="{ox-6:.1f}" y="{yy+4:.1f}" fill="{muted}" font-family="monospace" font-size="9.5" text-anchor="end">10^{int(lv)}</text>')
    for xv in [5, 10, 15, 20, 25, 30, 35]:
        xx = sx_a(xv)
        parts.append(f'<line x1="{xx:.1f}" y1="{oy:.1f}" x2="{xx:.1f}" y2="{oy+ch:.1f}" stroke="#21262d" stroke-width="1"/>')
        parts.append(f'<text x="{xx:.1f}" y="{oy+ch+15:.1f}" fill="{muted}" font-family="monospace" font-size="10" text-anchor="middle">{xv}</text>')

    parts.append(f'<line x1="{ox}" y1="{oy}" x2="{ox}" y2="{oy+ch}" stroke="{muted}" stroke-width="1"/>')
    parts.append(f'<line x1="{ox}" y1="{oy+ch}" x2="{ox+cw}" y2="{oy+ch}" stroke="{muted}" stroke-width="1"/>')
    parts.append(f'<text x="{ox+cw/2:.1f}" y="{oy+ch+34:.1f}" fill="{muted}" font-family="sans-serif" font-size="11" text-anchor="middle">Log-height span x = ln(N / M)</text>')
    parts.append(f'<text x="{px+14}" y="{oy+ch/2:.1f}" fill="{muted}" font-family="sans-serif" font-size="11" text-anchor="middle" transform="rotate(-90 {px+14} {oy+ch/2:.1f})">Correlation deficit 1 - Corr(K, S)</text>')

    for mode, col, pred_col in [("BULK", orange, cyan), ("FULL", green, yellow)]:
        rows = [r for r in biv_rows if r["mode"] == mode]
        emp_pts, pred_pts = [], []
        for r in rows:
            corr = r["cKS"] / math.sqrt(r["vK"] * r["vS"])
            def_emp = max(1e-12, 1.0 - corr)
            def_pred = r["vR"] / (2.0 * LN3 * LN3 * r["vK"])
            emp_pts.append((sx_a(r["x"]), sy_a(max(lmin, min(lmax, math.log10(def_emp))))))
            pred_pts.append((sx_a(r["x"]), sy_a(max(lmin, min(lmax, math.log10(def_pred))))))
        parts.append(f'<polyline fill="none" stroke="{pred_col}" stroke-width="1.6" stroke-dasharray="4,3" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in pred_pts) + '"/>')
        parts.append(f'<polyline fill="none" stroke="{col}" stroke-width="2" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in emp_pts) + '"/>')
        for x, y in emp_pts:
            parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="{col}"/>')

    lx, ly = ox + cw - 186, oy + 8
    parts.append(f'<rect x="{lx}" y="{ly}" width="180" height="72" rx="4" fill="#0d1117" fill-opacity="0.88" stroke="{border}" stroke-width="1"/>')
    for idx, (col, lbl) in enumerate([
        (orange, "BULK emp (overshoot)"),
        (cyan, "BULK exact vR/(2 ln3^2 vK)"),
        (green, "FULL emp (+1 perturb)"),
        (yellow, "FULL exact vR/(2 ln3^2 vK)"),
    ]):
        yy = ly + 15 + idx * 16
        parts.append(f'<line x1="{lx+8}" y1="{yy-3}" x2="{lx+24}" y2="{yy-3}" stroke="{col}" stroke-width="2"/>')
        parts.append(f'<text x="{lx+30}" y="{yy}" fill="{text_col}" font-family="monospace" font-size="9">{xml_escape(lbl)}</text>')

    # =========================================================================
    # Panel B: Dual EVT Standardized Density (M_K Gumbel vs ln M_R Gumbel(sig=1))
    # =========================================================================
    px = pxs[1]
    ox, oy, cw, ch = px + 58, py + 42, pw - 78, ph - 98
    parts.append(f'<text x="{px + pw/2:.1f}" y="{py + 22}" fill="{text_col}" font-family="sans-serif" font-size="12.5" font-weight="bold" text-anchor="middle">'
                 + xml_escape("B. Dual EVT: M_K (Gumbel) &amp; ln M_R (Frechet xi=1)") + "</text>")

    zmin, zmax = -2.5, 6.5
    dmin, dmax = 0.0, 0.42

    def sx_b(z): return ox + (z - zmin) / (zmax - zmin) * cw
    def sy_b(d): return oy + ch - (d - dmin) / (dmax - dmin) * ch

    for dv in [0.0, 0.1, 0.2, 0.3, 0.4]:
        yy = sy_b(dv)
        parts.append(f'<line x1="{ox:.1f}" y1="{yy:.1f}" x2="{ox+cw:.1f}" y2="{yy:.1f}" stroke="#21262d" stroke-width="1"/>')
        parts.append(f'<text x="{ox-6:.1f}" y="{yy+4:.1f}" fill="{muted}" font-family="monospace" font-size="10" text-anchor="end">{dv:.1f}</text>')
    for zv in [-2, 0, 2, 4, 6]:
        xx = sx_b(zv)
        parts.append(f'<line x1="{xx:.1f}" y1="{oy:.1f}" x2="{xx:.1f}" y2="{oy+ch:.1f}" stroke="#21262d" stroke-width="1"/>')
        parts.append(f'<text x="{xx:.1f}" y="{oy+ch+15:.1f}" fill="{muted}" font-family="monospace" font-size="10" text-anchor="middle">{zv:+d}</text>')

    parts.append(f'<line x1="{ox}" y1="{oy}" x2="{ox}" y2="{oy+ch}" stroke="{muted}" stroke-width="1"/>')
    parts.append(f'<line x1="{ox}" y1="{oy+ch}" x2="{ox+cw}" y2="{oy+ch}" stroke="{muted}" stroke-width="1"/>')
    parts.append(f'<text x="{ox+cw/2:.1f}" y="{oy+ch+34:.1f}" fill="{muted}" font-family="sans-serif" font-size="11" text-anchor="middle">Standardized block max z = (M - mu) / sigma</text>')
    parts.append(f'<text x="{px+14}" y="{oy+ch/2:.1f}" fill="{muted}" font-family="sans-serif" font-size="11" text-anchor="middle" transform="rotate(-90 {px+14} {oy+ch/2:.1f})">Probability density f(z)</text>')

    # Empirical standardized histograms for M_K (orange) and ln M_R (cyan)
    nbins = 27
    bw = (zmax - zmin) / nbins
    for data, mu_d, sig_d, col in [(max_K, mu_K_g, sig_K_g, orange), (ln_max_R, mu_R_g, sig_R_g, cyan)]:
        cnts = [0] * nbins
        for v in data:
            z = (v - mu_d) / sig_d
            bi = int((z - zmin) / bw)
            if 0 <= bi < nbins:
                cnts[bi] += 1
        pts = [(sx_b(zmin + (i + 0.5) * bw), sy_b(min(dmax, cnts[i] / (len(data) * bw)))) for i in range(nbins)]
        parts.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.8" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts) + '"/>')

    # Exact standard Gumbel PDF exp(-z - exp(-z)) (yellow dashed)
    g_pts = []
    for i in range(181):
        z = zmin + (zmax - zmin) * (i / 180.0)
        pdf = math.exp(-z - math.exp(-z))
        g_pts.append((sx_b(z), sy_b(pdf)))
    parts.append(f'<polyline fill="none" stroke="{yellow}" stroke-width="1.7" stroke-dasharray="5,3" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in g_pts) + '"/>')

    lx, ly = ox + cw - 186, oy + 8
    parts.append(f'<rect x="{lx}" y="{ly}" width="180" height="56" rx="4" fill="#0d1117" fill-opacity="0.88" stroke="{border}" stroke-width="1"/>')
    for idx, (col, lbl) in enumerate([
        (orange, "M_K (5,000 blocks x 200)"),
        (cyan, "ln M_R (Frechet xi=1)"),
        (yellow, "Exact Gumbel exp(-z-e^-z)"),
    ]):
        yy = ly + 15 + idx * 16
        parts.append(f'<line x1="{lx+8}" y1="{yy-3}" x2="{lx+24}" y2="{yy-3}" stroke="{col}" stroke-width="2"/>')
        parts.append(f'<text x="{lx+30}" y="{yy}" fill="{text_col}" font-family="monospace" font-size="9.2">{xml_escape(lbl)}</text>')

    # =========================================================================
    # Panel C: Erdos-Renyi Valuation Runs & First-Passage Overshoot Asymmetry
    # =========================================================================
    px = pxs[2]
    ox, oy, cw, ch = px + 58, py + 42, pw - 78, ph - 98
    parts.append(f'<text x="{px + pw/2:.1f}" y="{py + 22}" fill="{text_col}" font-family="sans-serif" font-size="12.5" font-weight="bold" text-anchor="middle">'
                 + xml_escape("C. Erdos-Renyi Runs &amp; First-Passage Asymmetry") + "</text>")

    xmin_c, xmax_c = 7.5, 16.5
    ymin_c, ymax_c = -1.0, 2.25

    def sx_c(lgN): return ox + (lgN - xmin_c) / (xmax_c - xmin_c) * cw
    def sy_c(v): return oy + ch - (v - ymin_c) / (ymax_c - ymin_c) * ch

    for yv in [-0.667, 0.0, 1.333, 2.0]:
        yy = sy_c(yv)
        is_th = abs(yv - ER_VMAX_SHIFT) < 0.01 or abs(yv - ER_LRISE_SHIFT) < 0.01
        col = yellow if is_th else "#21262d"
        dash = ' stroke-dasharray="4,3"' if is_th else ""
        parts.append(f'<line x1="{ox:.1f}" y1="{yy:.1f}" x2="{ox+cw:.1f}" y2="{yy:.1f}" stroke="{col}" stroke-width="1"{dash}/>')
        parts.append(f'<text x="{ox-6:.1f}" y="{yy+4:.1f}" fill="{muted}" font-family="monospace" font-size="9.5" text-anchor="end">{yv:+.2f}</text>')
    for nv in [8, 10, 12, 14, 16]:
        xx = sx_c(nv)
        parts.append(f'<line x1="{xx:.1f}" y1="{oy:.1f}" x2="{xx:.1f}" y2="{oy+ch:.1f}" stroke="#21262d" stroke-width="1"/>')
        parts.append(f'<text x="{xx:.1f}" y="{oy+ch+15:.1f}" fill="{muted}" font-family="monospace" font-size="10" text-anchor="middle">10^{nv}</text>')

    parts.append(f'<line x1="{ox}" y1="{oy}" x2="{ox}" y2="{oy+ch}" stroke="{muted}" stroke-width="1"/>')
    parts.append(f'<line x1="{ox}" y1="{oy+ch}" x2="{ox+cw}" y2="{oy+ch}" stroke="{muted}" stroke-width="1"/>')
    parts.append(f'<text x="{ox+cw/2:.1f}" y="{oy+ch+34:.1f}" fill="{muted}" font-family="sans-serif" font-size="11" text-anchor="middle">Scale N (BULK M = 10^6, 300k odds/scale)</text>')
    parts.append(f'<text x="{px+14}" y="{oy+ch/2:.1f}" fill="{muted}" font-family="sans-serif" font-size="11" text-anchor="middle" transform="rotate(-90 {px+14} {oy+ch/2:.1f})">Offset E[stat] - E[log2 K] (bits)</text>')

    bulk_rows = [r for r in biv_rows if r["mode"] == "BULK"]
    for key, col in [("vmax", red), ("vmax_int", orange), ("lrise", cyan), ("lfall", green)]:
        pts = [(sx_c(math.log10(r["N"])), sy_c(r[key] - r["log2K"])) for r in bulk_rows]
        parts.append(f'<polyline fill="none" stroke="{col}" stroke-width="2" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts) + '"/>')
        for x, y in pts:
            parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.0" fill="{col}"/>')

    lx, ly = ox + cw - 190, oy + ch - 78
    parts.append(f'<rect x="{lx}" y="{ly}" width="184" height="72" rx="4" fill="#0d1117" fill-opacity="0.88" stroke="{border}" stroke-width="1"/>')
    for idx, (col, lbl) in enumerate([
        (red, "V_max (all steps)"),
        (orange, "V_max interior (no v_K)"),
        (cyan, "L_rise (v=1 streak)"),
        (green, "L_fall (v>=2 streak)"),
    ]):
        yy = ly + 15 + idx * 16
        parts.append(f'<line x1="{lx+8}" y1="{yy-3}" x2="{lx+24}" y2="{yy-3}" stroke="{col}" stroke-width="2"/>')
        parts.append(f'<text x="{lx+30}" y="{yy}" fill="{text_col}" font-family="monospace" font-size="9.2">{xml_escape(lbl)}</text>')

    parts.append("</svg>")
    svg_str = "\n".join(parts)
    ET.fromstring(svg_str)
    with open(OUT_SVG, "w", encoding="utf-8") as f:
        f.write(svg_str)


def main():
    biv_rows, max_K, ln_max_R = parse_raw(RAW_CSV)

    # =========================================================================
    # PILLAR 1: BIVARIATE (K, S) COVARIANCE & 1/x CORRELATION-DEFICIT LAW
    # =========================================================================
    print("=" * 102)
    print("PILLAR 1: EXACT BIVARIATE (K, S) COVARIANCE & 1/x CORRELATION-DEFICIT LAW (300k Tight-Shell Odds/Scale)")
    print(f"Exact asymptotic Var(S)/Var(K) = (log2 3)^2 = {LOG2_3_SQ:.8f}")
    print("=" * 102)
    print(f"{'Scale':>10s} {'Mode':>5s} {'x':>7s} {'Var(S)/Var(K)':>14s} {'Var(R)':>9s} {'Corr(K,R)':>10s} {'1-Corr(K,S)':>13s} {'Pred 1-Corr':>13s} {'RelErr':>8s}")
    for r in biv_rows:
        corr_ks = r["cKS"] / math.sqrt(r["vK"] * r["vS"])
        corr_kr = r["cKR"] / math.sqrt(r["vK"] * r["vR"])
        def_emp = 1.0 - corr_ks
        # Exact leading-order prediction using Var(R | K) = Var(R) * (1 - corr(K,R)^2)
        def_pred = (r["vR"] * (1.0 - corr_kr * corr_kr)) / (2.0 * LN3 * LN3 * r["vK"])
        rel = abs(def_emp - def_pred) / def_emp * 100.0
        print(f"{r['N']:10d} {r['mode']:>5s} {r['x']:7.3f} {r['vS']/r['vK']:14.6f} {r['vR']:9.5f} {corr_kr:+10.5f} {def_emp:13.8f} {def_pred:13.8f} {rel:7.3f}%")

    # =========================================================================
    # PILLAR 2: DUAL FISHER-TIPPETT-GNEDENKO EVT (5,000 x 200 = 1,000,000 10^16 ORBITS)
    # =========================================================================
    print("\n" + "=" * 102)
    print(f"PILLAR 2: DUAL FISHER-TIPPETT-GNEDENKO EVT ({len(max_K):,} Disjoint Blocks x 200 = 1,000,000 Orbits at 10^16)")
    print(f"Exact Gumbel benchmark: xi = 0, skewness = {GUMBEL_SKEW:.6f}, excess kurtosis = {GUMBEL_EX_KURT:.6f}; scale=1 Var = pi^2/6 = {PI2_OVER_6:.6f}")
    print("=" * 102)

    mK, vK, skK, kuK = moments_skew_kurt(max_K)
    xiK, loK, hiK, muK, sigK, muK_g, sigK_g, lrtK0, pK0 = gev_mle_with_ci(max_K)
    print(f"  Block-Max Stopping Time M_K (Gumbel hypothesis xi = 0):")
    print(f"    Mean = {mK:.3f}, Var = {vK:.2f}, Skew = {skK:.5f} (Gumbel {GUMBEL_SKEW:.5f}), ExKurt = {kuK:.5f} (Gumbel 2.40000)")
    print(f"    GEV MLE: xi = {xiK:+.5f}, 95% CI [{loK:+.5f}, {hiK:+.5f}], mu = {muK:.3f}, sig = {sigK:.3f}, LRT(xi=0) = {lrtK0:.4f}, p = {pK0:.4f}")

    mR, vR, skR, kuR = moments_skew_kurt(ln_max_R)
    xiR, loR, hiR, muR, sigR, muR_g, sigR_g, lrtR0, pR0 = gev_mle_with_ci(ln_max_R)
    muRs, sigRs, sloRs, shiRs, lrtR1, pR1 = gumbel_scale_test(ln_max_R, 1.0)
    c_peak_imp = math.exp(muRs) / 200.0
    print(f"\n  Log Block-Max Peak Ratio ln M_R (Frechet xi_R = 1 <=> ln M_R ~ Gumbel(xi=0, sigma=1.000)):")
    print(f"    Mean = {mR:.5f}, Var = {vR:.5f} (exact pi^2/6 = {PI2_OVER_6:.5f}), Skew = {skR:.5f}, ExKurt = {kuR:.5f}")
    print(f"    GEV MLE: xi = {xiR:+.5f}, 95% CI [{loR:+.5f}, {hiR:+.5f}], LRT(xi=0) = {lrtR0:.4f}, p = {pR0:.4f}")
    print(f"    Gumbel scale test (H0: sigma = 1.000): sigma_hat = {sigRs:.5f}, 95% CI [{sloRs:.5f}, {shiRs:.5f}], LRT(sig=1) = {lrtR1:.4f}, p = {pR1:.4f}")
    print(f"    Implied Zipf prefactor C_peak = exp(mu_hat)/200 = {c_peak_imp:.5f} (Topic 15 exact C_peak = 0.8225)")

    # =========================================================================
    # PILLAR 3: ERDOS-RENYI VALUATION RUNS & FIRST-PASSAGE OVERSHOOT ASYMMETRY
    # =========================================================================
    print("\n" + "=" * 102)
    print("PILLAR 3: ERDOS-RENYI VALUATION RUNS & FIRST-PASSAGE OVERSHOOT ASYMMETRY (1e8..1e16)")
    print(f"Exact i.i.d. shifts: E[V_max - log2 K] = {ER_VMAX_SHIFT:+.5f}, E[L_rise - log2 K] = {ER_LRISE_SHIFT:+.5f}, E[V_max - L_rise] = +2.00000")
    print("=" * 102)
    print(f"{'Scale':>10s} {'Mode':>5s} {'E[log2K]':>9s} {'Vmax-lgK':>9s} {'Vint-lgK':>9s} {'Lris-lgK':>9s} {'Lfal-lgK':>9s} {'Vmax-Lris':>10s} {'Vint-Lris':>10s} {'Lris-Lfal':>10s}")
    for r in biv_rows:
        lg = r["log2K"]
        print(f"{r['N']:10d} {r['mode']:>5s} {lg:9.4f} {r['vmax']-lg:+9.4f} {r['vmax_int']-lg:+9.4f} "
              f"{r['lrise']-lg:+9.4f} {r['lfall']-lg:+9.4f} {r['vmax']-r['lrise']:+10.4f} "
              f"{r['vmax_int']-r['lrise']:+10.4f} {r['lrise']-r['lfall']:+10.4f}")

    build_svg(biv_rows, max_K, ln_max_R, muK_g, sigK_g, muR_g, sigR_g)
    print(f"\nWrote validated SVG figure to {OUT_SVG}")


if __name__ == "__main__":
    main()
