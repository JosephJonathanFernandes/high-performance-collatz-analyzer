# Topic 19: Odd-Prime Syracuse Transfer Operators $P_p$, Logarithmic-Height Green's Function $G(x_0, y)$, and Exact Terras Parity-Vector Permutation Cycles ($k \le 22$)

*Status: empirical & analytical research note (not peer reviewed). All numbers are regenerated verbatim by [`scripts/topic19_prime_ops_greens_terras_runner.cpp`](../scripts/topic19_prime_ops_greens_terras_runner.cpp) and [`scripts/topic19_analysis_and_plots.py`](../scripts/topic19_analysis_and_plots.py).*

> [!IMPORTANT]
> **Nothing in this note proves the Collatz conjecture.** Trajectory statistics cover `300,000` uniform odd integers in the tight 1% shell $[0.99, 1.00]\times 10^{16}$ (`25.05M` bulk steps, `38.82M` full steps), and exact Terras permutation cycle decompositions cover $k = 1 \dots 22$ (up to `4,194,304` residue classes). All caveats (including within-orbit step autocorrelation in naive multinomial LRTs) are reported verbatim.

---

## 1. Main Findings

1. **Doubly-Stochastic Odd-Prime Syracuse Operators $P_p$ ($p \in \{5, 7, 11, 13, 17, 23, 31\}$):**
   - For every prime $p \ge 5$ ($\gcd(p, 6) = 1$), each branch $x \mapsto (3x+1)\cdot 2^{-m} \pmod p$ is a bijection on $\mathbb{Z}/p\mathbb{Z}$, so the induced Syracuse Markov operator $P_p(x \to y) = \sum_{m=1}^\infty 2^{-m}\mathbf{1}[(3x+1)2^{-m} \equiv y \pmod p]$ is **exact doubly stochastic** — proving that its stationary measure is **strictly uniform** $\pi_p(r) \equiv 1/p$ (in sharp contrast to Tao's non-uniform 3-adic stationary measure, Topic 13).
   - Across `25,054,386` bulk steps ($M = 10^6$) at $10^{16}$, empirical $\hat\pi_p$ matches uniform $1/p$ to **`TV = 0.000092` (`p=5`) through `0.000498` (`p=31`)**, and empirical 1-step transition matrices $\hat P_p$ match exact closed-form $P_p$ across every row to **`MaxRowTV = 0.000278` (`p=5`) through `0.001316` (`p=17`)**. In contrast, `FULL` ($M = 1$) orbits show `60×–100×` larger uniformity deviations (`TV = 0.00569` to `0.03351`) caused by the arithmetic terminal funnel.
   - *Spectral-gap finding:* Small multiplicative order $\operatorname{ord}_p(2)$ does **not** slow down $P_p$ because the $+1$ affine shift breaks multiplicative coset trapping: `p = 7` ($\operatorname{ord}_7(2) = 3$) achieves the **largest spectral gap** `0.471367` (`|\lambda_2| = 0.528633`), whereas primitive-root `p = 5` ($\operatorname{ord}_5(2) = 4$) has the smallest gap `0.299186` (`|\lambda_2| = 0.700814`).

2. **Exact Logarithmic-Height Green's Function $G(x_0, y)$ & `208,602` LRT Falsification of Continuum Brownian Decay:**
   - Across `300,000` tight-shell $10^{16}$ bulk orbits ($x_0 = \ln(n_0/10^6) = 23.02083$), the bulk occupation density over $y \in [6, 20]$ plateaus at **`3.478314 ± 0.005385`** odd steps/nat, matching exact $1/|\ln(3/4)| = 3.476059$ to **`0.0649%` (`0.42σ`)**.
   - Above the starting height ($y = x_0 + u$, $u > 0$), the continuum Brownian Green's function predicts $G(x_0, x_0 + u) \propto e^{-\theta_{\text{BM}} u}$ with $\theta_{\text{BM}} = |\ln(3/4)|/(\ln 2)^2 = 0.598773$, whereas the exact discrete Syracuse martingale predicts $\theta^* = 1.000000$:
     - Disjoint-bin exponential MLE over $u \in [0.5, 10.0]$ (`1,036,201` steps): **$\hat\theta = 0.980879$**, decisively falsifying continuum Brownian decay (`LRT(BM) = 208,602.4`).
     - Over $u \in [2.0, 10.0]$ (`238,797` steps): **$\hat\theta = 1.015328$**, again falsifying Brownian decay (`LRT(BM) = 52,682.3`).
     - *Statistical caveat:* Because consecutive steps within a single above-start excursion are positively correlated, naive independent-step multinomial CIs (`[1.0112, 1.0195]`) understate true trajectory-level standard errors and formally exclude `1.0000` (`LRT = 53.6`), even though $\hat\theta$ sits within `1.5%` of $\theta^* = 1$ vs. `69.6%` away from $\theta_{\text{BM}} = 0.5988$.

3. **Exact Exhaustive Terras Parity-Vector Permutation Cycles ($k = 1 \dots 22$, up to `4,194,304` Elements):**
   - **LSB-first 2-adic isometry $Q_k(x) = \sum_{j=0}^{k-1}(T^j(x)\bmod 2)2^j$:**
     - Across **all** $k = 1 \dots 22$, **100% of cycles have exact power-of-2 length** (`non_pow2_cycles = 0`, `max_odd_factor = 1` across all `18,827` cycles at $k = 22$).
     - From $k = 6$ through $k = 22$ (`17` consecutive powers of 2), the longest-cycle fraction $L_{\max}(k)/2^k$ is **locked identically at `1/16 = 0.062500`** (`L_max(22) = 262,144 = 2^{18}`), directly certifying Bernstein–Lagarias's ever-doubling ergodic 2-adic ball of measure $2^{-4}$. Total cycles grow exponentially to `C(22) = 18,827` (`324` fixed points).
   - **MSB-first bit-reversed bijection $\tilde Q_k(x) = \sum_{j=0}^{k-1}(T^j(x)\bmod 2)2^{k-1-j}$:**
     - Bit reversal breaks the 2-adic isometry and collapses the permutation into **Golomb–Dickman random-permutation scaling**: mean $L_{\max}(k)/2^k$ over $k = 10 \dots 22$ is **`0.629884`** vs. exact Golomb–Dickman $\lambda_{\text{GD}} = \mathbf{0.624330}$ (`0.89%` error), while total cycle count drops `570×` to **`C(22) = 33`** (`6` fixed points; mean excess over $H_{2^k}$ is `+15.33` cycles).

---

## 2. Figure & Summary Tables

![Topic 19 odd-prime operators, log-height Green's function, and Terras permutation cycles](../data/prime_ops_greens_terras_perm.svg)

### Pillar 1: Exact Odd-Prime Syracuse Transfer Operators $P_p$ (`25.05M` Bulk vs. `38.82M` Full Steps)

| Prime $p$ | $\operatorname{ord}_p(2)$ | Exact $|\lambda_2(P_p)|$ | Spectral Gap | `BULK` $\pi_p$ TV | `FULL` $\pi_p$ TV | `BULK` $P_p$ Max-Row TV |
|---:|---:|---:|---:|---:|---:|---:|
| `5` | `4` | `0.70081373` | `0.29918627` | `0.0000921` | `0.0056853` | `0.0002778` |
| `7` | `3` | `0.52863281` | `0.47136719` | `0.0001171` | `0.0107326` | `0.0004141` |
| `11` | `10` | `0.54835326` | `0.45164674` | `0.0002961` | `0.0148245` | `0.0009164` |
| `13` | `12` | `0.61675864` | `0.38324136` | `0.0002085` | `0.0227791` | `0.0009246` |
| `17` | `8` | `0.54603374` | `0.45396626` | `0.0003025` | `0.0228124` | `0.0013155` |
| `23` | `11` | `0.59423873` | `0.40576127` | `0.0004601` | `0.0193039` | — |
| `31` | `5` | `0.55202687` | `0.44797313` | `0.0004982` | `0.0335146` | — |

### Pillar 2: Selected Green's Function Profile $G(x_0, y)$ (`300,000` Bulk Orbits, $x_0 = 23.021$)

| Height $y$ | Empirical $G(y)$ | Discrete Syracuse ($\theta^*=1$) | Continuum Brownian ($\theta_{\text{BM}}=0.599$) |
|---:|---:|---:|---:|
| `0.25` | `1.24990` | `0.76890` | `0.48327` |
| `5.25` | `3.45731` | `3.45782` | `3.32614` |
| `15.25` | `3.50924` | `3.47606` | `3.47568` |
| `23.25` *(first step peak)* | `5.74681` | `2.76413` | `3.03035` |
| `25.25` | `0.64249` | `0.37408` | `0.91497` |
| `28.25` | `0.03071` | `0.01862` | `0.15180` |
| `30.25` | `0.00398` | `0.00252` | `0.04583` |

### Pillar 3: Exact Terras Permutation Cycles: LSB $Q_k$ vs. MSB $\tilde Q_k$ ($k = 1 \dots 22$)

| $k$ | $2^k$ | $H_{2^k}$ | LSB $C(k)$ | LSB Fix | LSB $L_{\max}/2^k$ | LSB Non-$2^m$ | MSB $C(k)$ | MSB Fix | MSB $L_{\max}/2^k$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `6` | `64` | `4.74` | `39` | `22` | `0.062500` | `0` | `13` | `4` | `0.296875` |
| `10` | `1,024` | `7.51` | `253` | `68` | `0.062500` | `0` | `17` | `5` | `0.674805` |
| `14` | `16,384` | `10.28` | `1,217` | `144` | `0.062500` | `0` | `21` | `6` | `0.775574` |
| `18` | `262,144` | `13.05` | `5,035` | `212` | `0.062500` | `0` | `27` | `8` | `0.820427` |
| `20` | `1,048,576` | `14.44` | `9,775` | `254` | `0.062500` | `0` | `37` | `9` | `0.609004` |
| **`22`** | **`4,194,304`** | **`15.83`** | **`18,827`** | **`324`** | **`0.062500`** | **`0`** | **`33`** | **`6`** | **`0.618517`** |

---

## 3. Reproduction

Tested on Intel Xeon @ 2.30 GHz (2 cores / 2 threads, 7.8 GiB RAM), Ubuntu 24.04, `g++ 13.3.0` (`-O3 -march=native -Wall -Wextra -Wpedantic`, zero warnings; `4.56 s` wall time) and Python 3.12 (stdlib only):

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread \
    scripts/topic19_prime_ops_greens_terras_runner.cpp -o /tmp/topic19_runner
/tmp/topic19_runner > data/topic19_prime_ops_greens_terras_raw.csv
python3 scripts/topic19_analysis_and_plots.py
```

## 4. References

- R. Terras (1976), *"A stopping time problem on the positive integers"*, *Acta Arithmetica* 30(3), 241–252. <https://eudml.org/doc/205476>
- D. J. Bernstein & J. C. Lagarias (1996), *"The $3x+1$ conjugacy map"*, *Canadian Journal of Mathematics* 48(6), 1154–1169; see also *"Parity sequences of the $3x+1$ map on the 2-adic integers and Euclidean embedding"*, arXiv:1805.00133v6. <https://arxiv.org/html/1805.00133v6>
- S. W. Golomb (1964) / L. A. Shepp & S. P. Lloyd (1966) Golomb–Dickman constant ($\lambda_{\text{GD}} \approx 0.624330$); see summary in arXiv:2502.07110. <https://arxiv.org/pdf/2502.07110>
