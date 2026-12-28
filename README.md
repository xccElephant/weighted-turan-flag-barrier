# A Universal Finite-Order Flag-Algebra Barrier for Weighted Hypergraph Turán Densities

**Author:** Chucheng Xiang (`xcc2020@mail.ustc.edu.cn`) · ORCID: [`0009-0000-3310-5528`](https://orcid.org/0009-0000-3310-5528)  
**License:** MIT

This repository contains the standalone manuscript and zero-float exact rational verification suite for the paper:

> **A Universal Finite-Order Flag-Algebra Barrier for Weighted Hypergraph Turán Densities**

## Overview of Results

Following James, Lidický, and Mubayi (`arXiv:2610.39085`), a weighted $3$-graph $w : \binom{V}{3} \to \mathbb{N}$ is $(F, t)$-free if every copy of $F$ has total edge weight strictly less than $t$, with weighted Turán density $\pi_{\mathbb{N}}(F, t) = \lim_{n \to \infty} \operatorname{ex}_{\mathbb{N}}(n, F, t) / \binom{n}{3}$.

1. **Universal Bare Finite-Order Flag-Algebra Barrier (Theorem 1.1 & Proposition 1.2):**
   Let $F$ be any $3$-graph with $e(F) \ge 2$ satisfying the $3$-partite balance condition
   $$e_F(C_1, C_2, C_3) - k \cdot b_F(C_1, C_2, C_3) \le 1 \qquad \forall \text{ disjoint } C_1, C_2, C_3 \subseteq V(F).$$
   Then for every fixed order $N \ge \max(4, v(F))$, the bare Order-$N$ flag-algebra SDP upper bound for $\pi_{\mathbb{N}}(F, k \cdot e(F) + 2)$ is **strictly greater than $k$** ($\operatorname{SDP}_N > k$), even upon adjoining any upper bound $p(w = k+1) \le c_0$ ($c_0 > 0$) or any linear inequality $p(w \le k-1) \ge c\,p(w = k+1)$ with $c \in (0, 1)$. In particular, bare finite-order flag algebras cannot prove Conjecture 1 of `arXiv:2610.39085` for $(K_4^{(3)}, 4k+2)$ ($k \ge 1$) **nor even James–Lidický–Mubayi's already-proved theorem for $(F_5, 3k+2)$ ($k \ge 1$)**, nor the analogous statements for $K_4^{(3)-}$, the tight $5$-cycle $C_5^{(3)}$, the Fano plane $F_7$, $K_r^{(3)}$ ($r \ge 4$), or $F_{3,2}$ ($k \ge 2$). Conversely, for the $2$-edge $3$-graphs $K_{1,1,2}^{(3)}$, $P_2^{(3)}$, and $M_2^{(3)}$, bare flag algebras immediately certify $\operatorname{SDP}_N = k$ at Orders $4, 5, 6$.

2. **Sharp Order-5 Vertex-Degree Stationarity Dichotomy and Bowtie Obstruction (Theorem 1.3):**
   - For $(F_5, 3k+2)$ ($k \ge 1$, full alphabet $\mathbb{N}$), adjoining exact vertex-degree stationarity $M_{\sigma_1,3}(x)(d_w - M) = 0$ immediately forces $M \le k$ at Order 5 via a short combinatorial double-count without using any PSD block.
   - In contrast, for $(K_4^{(3)}, 6)$ at Order 5, exact vertex-degree stationarity still leaves a strictly positive gap: we certify an explicit $32$-graph exact rational primal witness with common denominator $300{,}000$, exact density $M = 101/100 > 1$, exact stationarity $M_{\sigma_1,3}(x)(d_w - 101/100) = 0$, $p(B)/p(A) = 361/436 > 1/2$, and exact rational $LDL^T$ PSD across all five Order-5 blocks.
   - We prove a structural obstruction showing that augmenting Theorem 1.1's hypergraphon ansatz (supported on $\{k-1, k, k+1\}$-weighted $N$-graphs) with the bowtie $G_2$ and $G_{-1}$ provably cannot satisfy $\operatorname{Var}_v(d_w(v)) = 0$ at any order $N \ge 5$, leaving the general-$N$ stationary barrier for $(K_4^{(3)}, 4k+2)$ open.

3. **Elementary $2$-Active Pair-Peeling Bound (Theorem 1.4):**
   Every $(K_4^{(3)}, 6)$-free $\{0,1,2\}$-weighted $3$-graph $(A, B)$ satisfies $|A| \le 2|B| + \binom{n}{2}$, giving the computer-free inequality $\pi_{\mathbb{N}}(K_4^{(3)}, 6) \le 1 + \frac{1}{2}\pi(K_4^{(3)-})$ (hence $\le 7/6 \approx 1.1667$ completely computer-free via de Caen's bound $\pi(K_4^{(3)-}) \le 1/3$ and $\le 8/7 \approx 1.1429$ via $\pi(K_4^{(3)-}) = 2/7$).

## Repository Layout

- `paper/main.tex` — Standalone LaTeX manuscript.
- `paper/main.pdf` — Compiled PDF (11 pages).
- `verify_barrier.py` — Self-contained zero-float exact rational verifier (Python 3 standard library only; `fractions.Fraction`, exact pivoted rational $LDL^T$, and zero `assert`-only checks).
- `SHA256SUMS.txt` — SHA-256 integrity manifest covering all release files.
- `CITATION.cff` — Machine-readable citation metadata.
- `LICENSE` — MIT License.
- `RELEASE-GUIDE.md` — Packaging and submission checklist for GitHub, Zenodo, aiXiv, Hexagon, and journals.

## Verification

Requires only Python 3.8+ (zero external packages, zero floating-point operations in any verification check, and zero `assert`-only checks):

```bash
sha256sum -c SHA256SUMS.txt
python3 -I verify_barrier.py
python3 -O verify_barrier.py
```

All six exact rational verification suites complete in under 10 seconds with zero floating-point arithmetic used in any verification check (and every check unconditionally enforced under both `python3 -I` and `python3 -O`):

- **Suite 1:** Exhaustive $4^{v(F)}$ check of Condition $(\star_1)$ and $(\star_2)$ on 12 hypergraph families.
- **Suite 2:** Order-5 exact rational Theorem 1.1 check for $(K_4^{(3)}, 6)$ across all 5 blocks ($352$ graphs), including $c \in \{1/2, 99/100\}$.
- **Suite 3:** Order-5 exact rational Theorem 1.1 check for $(F_5, 5)$ across all 5 blocks ($199$ graphs), including $c \in \{1/2, 99/100\}$.
- **Suite 4:** Order-6 exact rational checks on `s0_m3` and `s2_m4` (explicitly confirming 2-point Vandermonde necessity for $k_0 = 1$) valid simultaneously for $(K_4^{(3)}, 6)$ and $(F_5, 5)$.
- **Suite 5:** Full-alphabet $k = 2$ exact rational checks for $(K_4^{(3)}, 10)$ at Order 4 ($71$ graphs, $10 \times 10$ block) and $(F_5, 8)$.
- **Suite 6:** Exhaustive check of the $(F_5, 5)$ stationarity collapse over all $220$ full-alphabet 5-graphs, exact rational `LDL^T` certification of the $32$-graph $(K_4^{(3)}, 6)$ Order-5 stationary witness at $M = 101/100$, and exhaustive $n = 4, 5$ checks of Theorem 1.4.

## Building the Manuscript

```bash
cd paper
pdflatex main.tex
pdflatex main.tex
```
