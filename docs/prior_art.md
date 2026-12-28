# Prior Art & Literature Context

Every source below was verified via web search with its primary URL recorded. No references are cited from memory.

---

## 1. Foundational Literature (With Verified URLs)

1. **Riho Terras (1976)**, *"A stopping time problem on the positive integers"*, *Acta Arithmetica* 30(3), 241–252.
   - URL: <https://eudml.org/doc/205476> (PDF: <https://matwbn.icm.edu.pl/ksiazki/aa/aa30/aa3034.pdf>)
   - **Key result:** Proved that almost all positive integers (density 1) have a finite stopping time (the first iterate strictly less than $n$) and established the exact parity-vector / 2-adic equidistribution framework (Terras bijection on $\mathbb{Z}/2^k\mathbb{Z}$).

2. **C. J. Everett (1977)**, *"Iteration of the number-theoretic function $f(2n) = n$, $f(2n+1) = 3n+2$"*, *Advances in Mathematics* 25(1), 42–45.
   - URL: <https://www.semanticscholar.org/paper/Iteration-of-the-number-theoretic-function-f(2n)-%3D-Everett/b2eb90efdd86b7e8284104ea5d823ad4e5901dd5>
   - **Key result:** Independently proved that almost all positive integers have a finite stopping time, using parity-sequence equidistribution modulo $2^k$.

3. **Jeffrey C. Lagarias (1985 / 2003 / 2010)**, *The $3x+1$ Problem: An Annotated Bibliography (1963–1999)* and *The $3x+1$ Problem: An Overview*.
   - Annotated Bibliography (arXiv:math/0309224): <https://arxiv.org/pdf/math/0309224>
   - Overview (arXiv:0910.1944): <https://arxiv.org/pdf/0910.1944>
   - Author's $3x+1$ resource page: <https://websites.umich.edu/~lagarias//3x+1.html>
   - **Key result:** Comprehensive survey of the $3x+1$ problem, stopping-time density, stochastic heuristics, cycle bounds, and computational records.

4. **Jeffrey C. Lagarias & Alan Weiss (1992)**, *"The $3x+1$ Problem: Two Stochastic Models"*, *The Annals of Applied Probability* 2(1), 229–261.
   - URL: <https://projecteuclid.org/journals/annals-of-applied-probability/volume-2/issue-1/The-3x--1-Problem-Two-Stochastic-Models/10.1214/aoap/1177005779.full>
   - **Key result:** Formulates random-walk and branching-process models of Collatz trajectories, predicts the total stopping-time extremal constant $\gamma_0 \approx 41.677647$, and derives large-deviation / stochastic drift properties.

5. **Terence Tao (2019 / 2022)**, *"Almost all orbits of the Collatz map attain almost bounded values"*, *Forum of Mathematics, Pi* (2022), arXiv:1909.03562.
   - URL: <https://arxiv.org/abs/1909.03562>
   - **Key result:** Proved that for any function $f(N) \to \infty$, almost all positive integers $N$ (in logarithmic density) have $\operatorname{Col}_{\min}(N) < f(N)$, using Syracuse random variables and 2-adic / 3-adic distributional analysis.

6. **David Barina (2025)**, *"Improved verification limit for the convergence of the Collatz conjecture"*, *The Journal of Supercomputing* 81(7), article 810.
   - Live verification project page: <https://pcbarina.fit.vutbr.cz/>
   - **Key result:** Verified convergence of the Collatz conjecture for all integers $n < 2^{71} \approx 2.36 \times 10^{21}$ (with ongoing distributed runs past $2075 \times 2^{60} \approx 2^{71.02}$).

7. **John Simons & Benne de Weger (2005)**, *"Theoretical and computational bounds for $m$-cycles of the $3n+1$-problem"*, *Acta Arithmetica* 117(1), 51–70.
   - URL: <https://eudml.org/doc/278746>
   - **Key result:** Combined Baker's linear forms in logarithms with computational verification to rule out all non-trivial $m$-cycles with $m \le 68$.

8. **Christopher Hercher (2023)**, *"There are no Collatz $m$-Cycles with $m \le 91$"*, arXiv:2201.00406.
   - URL: <https://arxiv.org/pdf/2201.00406>
   - **Key result:** Extended the non-existence proof for non-trivial Collatz cycles to all $m \le 91$ (implying any non-trivial cycle has length at least $\sim 1.14 \times 10^{11}$).

9. **David Applegate & Jeffrey C. Lagarias (1995 / 2003)**, *"The Distribution of $3x+1$ Trees"*, *Experimental Mathematics* 4(3), 193–209, and *"Lower bounds for the total stopping time of $3x+1$ iterates"*, *Math. Comp.* 72, 1035–1049.
   - URLs: <https://websites.umich.edu/~lagarias/3x%2B1.html> and <https://arxiv.org/pdf/math/0103054>
   - **Key result:** Established exact branching-tree structure and distribution statistics of reverse $3x+1$ trees and proved lower bounds on total stopping times via finite tree certificates.

10. **Ilia Krasikov & Jeffrey C. Lagarias (2003)**, *"Bounds for the $3x+1$ problem using difference inequalities"*, *Acta Arithmetica* 109(3), 237–258.
    - URL: <https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/109/3/81918/bounds-for-the-3x-1-problem-using-difference-inequalities>
    - **Key result:** Derived difference-inequality lower bounds $\pi_1(x) \ge x^{0.84}$ for the count of integers below $x$ whose trajectories reach $1$, using reverse-tree branching dynamics modulo $3^k$.

11. **J. D. Biggins (1977)**, *"Chernoff's theorem in the branching random walk"*, *Journal of Applied Probability* 14(3), 630–636.
    - URL: <https://www.cambridge.org/core/journals/journal-of-applied-probability/article/chernoffs-theorem-in-the-branching-random-walk/6297C5BB26AA309E343AA7F0D3CF4682>
    - **Key result:** Established the exact large-deviation speed of the leftmost particle in a supercritical branching random walk via Legendre duality.

12. **Bernard Derrida & Herbert Spohn (1988)**, *"Polymers on disordered trees, spin glasses, and traveling waves"*, *Journal of Statistical Physics* 51(5–6), 817–840.
    - URL: <https://www.phys.ens.fr/~derrida/PAPIERS/1988/spohn88.pdf>
    - **Key result:** Characterized the freezing phase transition of tree partition functions $Z_d(t)$ at the critical saddle point $t_c$ where the annealed free energy meets the glassy linear branch.

13. **Daniel J. Bernstein & Jeffrey C. Lagarias (1996) / 2-adic parity-sequence automorphism literature**, *"Parity sequences of the $3x+1$ map on the 2-adic integers and Euclidean embedding"*, arXiv:1805.00133v6.
    - URL: <https://arxiv.org/html/1805.00133v6>
    - **Key result:** Analyzed the 2-adic conjugacy/parity-vector automorphism $Q_k$ on $\mathbb{Z}/2^k\mathbb{Z}$, proving ever-doubling power-of-2 cycles and local 2-adic ergodicity on balls of measure $2^{-m}$.

14. **B. V. Gnedenko (1943)**, *"Sur la distribution limite du terme maximum d'une série aléatoire"*, *Annals of Mathematics* 44(3), 423–453.
    - URL: <https://www.semanticscholar.org/paper/Sur-La-Distribution-Limite-Du-Terme-Maximum-D%27Une-Gnedenko/086359333f18f422fe9b5a5e86914c2faa1fed4f>
    - **Key result:** Established the three Fisher–Tippett–Gnedenko extreme-value domains of attraction (Gumbel $\xi=0$, Fréchet $\xi>0$, Weibull $\xi<0$) for block maxima.

15. **Louis Gordon, Mark F. Schilling & Michael S. Waterman (1986)**, *"An extreme value theory for long head runs"*, *Probability Theory and Related Fields* 72(2), 279–287.
    - URL: <https://blog.thegrandlocus.com/static/misc/Gordon_Schilling_Waterman_1986.pdf>
    - **Key result:** Derived the exact asymptotic mean $\log_2(K/2) + \gamma/\ln 2 - 1/2$ and extreme-value distribution of the longest consecutive run in $K$ i.i.d. Bernoulli trials.

16. **Ned Glick (1978)**, *"Breaking Records and Breaking Boards"*, *The American Mathematical Monthly* 85(1), 2–26 (exposition of A. Rényi 1962 record-breaking theory).
    - URL: <https://www.thp.uni-koeln.de/krug/teaching-Dateien/WS2011/Glick1978.pdf>
    - **Key result:** Synthesized Rényi's exact harmonic record-count law $H_M \sim \ln M + \gamma_{\text{EM}}$ and $\mathrm{Exp}(1)$ inter-record log-spacing for stationary i.i.d. sequences.

17. **Kenneth Hicks, Gary L. Mullen, Joseph L. Yucas & Ryan Zavislak (2008)**, *"A polynomial analogue of the $3n+1$ problem"*, *The American Mathematical Monthly* 115(7), 615–622; and **Gil Alon, Angelot Behajaina & Elad Paran (2024)**, *"On the stopping time of the Collatz map in $\mathbb{F}_2[x]$"*, *Finite Fields and Their Applications* 99, 102473.
    - URL: <https://arxiv.org/abs/2401.03210>
    - **Key result:** Introduced the carry-free polynomial Collatz map $T(f) = ((x+1)f+1)/x$ over $\mathbb{F}_2[x]$, proved universal termination with quadratic (Hicks et al.) and $O(\deg(f)^{1.5})$ (Alon et al.) worst-case stopping-time bounds, and studied linear mean stopping-time scaling.

18. **Keith R. Matthews & A. M. Watts (1984)**, *"A generalization of Hasse's generalization of the Syracuse algorithm"*, *Acta Arithmetica* 43(2), 167–175.
    - URL: <https://eudml.org/doc/205897>
    - **Key result:** Introduced the residue-dependent mod-$d$ generalized Syracuse maps and characterized their contractive vs. divergent regimes via the multiplier product $\prod m_i$ relative to $d^d$ (for $d=3$ with $m_0=1$, the critical threshold $m_1 m_2 = 27$).

19. **Frank Spitzer (1956)**, *"A combinatorial lemma and its application to probability theory"*, *Transactions of the American Mathematical Society* 82(2), 323–339.
    - URL: <https://doi.org/10.2307/1993051>
    - **Key result:** Established Spitzer's fluctuation identity for random-walk suprema, yielding exact closed-form series for the no-overshoot probability $p_0 = \exp(-\sum_{k\ge 1} \mathbb{P}(S_k>0)/k)$ and expected peak-attainment time $\mathbb{E}[\tau_{\text{peak}}] = \sum_{k\ge 1}\mathbb{P}(S_k>0)$.

20. **Leo J. Guibas & Andrew M. Odlyzko (1981)**, *"String overlaps, pattern matching, and non-transitive games"*, *Journal of Combinatorial Theory, Series A* 30(2), 183–208 (see also J. Noonan & D. Zeilberger 1998 exposition).
    - URL: <https://arxiv.org/pdf/math/9806036>
    - **Key result:** Derived exact pattern waiting times from self-overlap correlation polynomials ($\mathbb{E}[\tau_W] = \sum c_j 2^{k-j}$) and Conway's non-transitive head-to-head winning probabilities for Penney's game.

---

## 2. Classification of Repository Findings Against Prior Art

Each finding in this repository is classified as **known** (established in published literature), **partly known** (standard mechanism or known asymptotically, with specific empirical dataset/scaling here), or **no source found** (no exact prior match located in the literature searched, though still empirical/elementary).

| Finding / Module | Classification | Literature Assessment & Honesty Note |
|---|---|---|
| **Finding 1** (`drift_law`: $S(n)$ vs. $\ln n / |\mu_n|$) | **Known** *(algebraic identity)* | Direct telescoping identity of the Syracuse map; circular when $\mu_n$ is taken from the same trajectory (see `docs/SCIENTIFIC_AUDIT.md`). |
| **Finding 2** (`drift_spectrum`: residue-class drift mod $2^k$) | **Known** | Direct consequence of Terras (1976) / Everett (1977) parity-vector equidistribution on $\mathbb{Z}/2^k\mathbb{Z}$. |
| **Finding 3** (`drift_convergence`: $\mu_k$ across $k=10\dots 15$) | **Partly known** | Convergence of 2-adic step averages to $\ln(3/4)$ is standard (Terras 1976; Lagarias & Weiss 1992). The $-0.3492$ offset at $50\text{M}$ is a finite-size per-trajectory averaging effect, not a new asymptotic constant. |
| **Modules 22 & 25** (Finite-size scaling of $\mu_{\text{traj}}(N)$ up to $10^{11}$ + pre-registered predictions) | **Partly known** | The $O(1/\ln N)$ finite-size bias of $\mathbb{E}[1/K(n)]$ follows from standard random-walk / inverse-stopping-time asymptotics; the specific 128-bit exact dataset up to $N = 10^{11}$ and git-timestamped blind prediction ledger are original empirical artifacts of this repo. |
| **Module 27** (Oscillation test in finite-size residuals) | **Not significant** | Raw $p = 0.173$, Bonferroni $p_{\text{adj}} = 1.000$ — no effect detected. |
| **Finding 4** (`v2_markov`: global independence of $v_2$) | **Known** | Follows from Terras (1976) / Everett (1977) equidistribution of parity vectors and the 2-adic Haar measure (Lagarias 1985/2010; Tao 2019). |
| **Finding 5 & 5b** ($2^k-1$ and $(2^k-1)/3$ $v_2$ lemmas) | **Known** | Elementary modular arithmetic; the $k-1$ consecutive $v_2=1$ steps for $2^k-1$ are classical folklore in the $3x+1$ literature (Lagarias 2010). Global stopping-time extremality remains an empirical observation, not a theorem. |
| **Finding 6** (`binary` / `heatmap` / `importance`: binary feature OLS) | **Partly known** | Dependence on trailing 1-bit runs follows from the $2^k-1$ mechanism; the 11- and 19-feature OLS regressions are exploratory descriptive fits. |
| **Finding 7** (`growth` / `tree`: reverse tree growth $k \approx 1.2637$) | **Known** | Reverse Collatz tree branching factor ($\approx 1.26\dots$ / related to Collatz tree growth studied in Lagarias's bibliography) is well known. |
| **Finding 8** (`near_cex`: peak/start ratio $R(n)$ up to 50M / $10^{12}$) | **Known** | Glide and excursion / path-record searches have been tabulated far beyond $10^{12}$ (see Eric Roosendaal's tables referenced in Lagarias 2010 and Barina 2025). |
| **Finding 9** (`graph`: DFS cycle check up to 50M) | **Known** *(vastly superseded)* | Barina (2025) verified all $n < 2^{71} \approx 2.36 \times 10^{21}$; Hercher (2023) ruled out all $m$-cycles with $m \le 91$. The 50M DFS is a local sanity check only. |
| **Modules 30–40** (128-bit exact drift decomposition, $10^{12}$ record sieve, 2-adic density certification, cumulants, Diophantine cycle check) | **Partly known** | Underlying theorems (telescoping identity, Terras bijection, Simons–de Weger / Hercher cycle bounds, Lagarias–Weiss cumulants) are **known** in the literature. The self-contained single-machine C++20 128-bit implementation and verified CSV datasets up to $10^{11}$–$10^{12}$ are engineering/empirical contributions of this repository. |
