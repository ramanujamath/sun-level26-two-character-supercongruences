# Two-character supercongruences for Sun's level-26 sums

**Author:** Sumit Kumar Jha (Greater Noida, India)

This repository contains a manuscript and verification code on the p-adic analogues of two of Z.-W. Sun's level-26 Ramanujan-type series for 1/π (arXiv:2505.02767). Here

$$S_n(x)=\sum_{i,j=0}^{n}\binom{n}{i}^2\binom{n}{j}^2\binom{i+j}{i}x^{i+j}$$

is Sun's $S_n^{(2)}(x)$. The two congruences are, for primes $p$ outside a small bad set,

$$\sum_{k=0}^{p-1}\frac{(7k+1)S_k(1/11)}{9^k}\equiv\frac{p}{26}\Big(35\Big(\frac{-39}{p}\Big)-9\Big(\frac{13}{p}\Big)\Big),\qquad
\sum_{k=0}^{p-1}\frac{(1365k+181)S_k(1/18)}{16^k}\equiv p\Big(221\Big(\frac{-2}{p}\Big)-40\Big(\frac{5}{p}\Big)\Big)\pmod{p^2}.$$

Both points lie on the level-26 curve $x=t/(1+2t)$, $z=t$, at $t_0=1/9$ and $t_0=1/16$. The companion paper is [sun-level26-ramanujan-series](https://github.com/ramanujamath/sun-level26-ramanujan-series).

## Results

| Status | Statement |
|---|---|
| **Proved** (Theorem A) | For $p\ge5$ and any $t$ with $1+2t$ a $p$-adic unit, the truncated combination $\mathcal I=(1-t)T_1-tT_0-\frac{t(1+t)}{1+2t}T_x$ satisfies $\mathcal I\equiv -p\,t\,(1+4t)^{(p-1)/2}\pmod{p^2}$. This yields the second character $((1+4t)/p)$. The only cited input is the period lemma for the two logarithmic solutions (Batyrev, Stienstra, Hosono–Lian–Yau). The power-series identities it is used for are verified to order $t^{150}$. |
| **Conditional** (Theorem B) | Sun's two congruences, for $p\notin\{2,3,5,7,11,13\}$ and $p\notin\{2,3,5,7,13\}$ respectively, assuming Hypothesis 5.1 on the crystalline Frobenius $\Phi$ of the two-parameter family. Apart from standard crystalline facts, this comes down to **two remaining inputs**; see below. Everything else is proved: good reduction of the CM fibres (Proposition 7.1); the CM character, determined from exact sums at seven (resp. twelve) test primes; the structure of $\Phi$ at the MUM point (Proposition 5.3); and the all-order Lucas congruences for $F$ and the mirror maps (Proposition 3.3, Theorem 3.6). |
| **Proved** (Theorem C) | The congruence at $t=-1$ modulo $p^3$. |

Theorem B reduces to Theorem A together with the CM congruences $7T_0+22\Theta\equiv7p(-39/p)$ and $13T_0+45\Theta\equiv13p(-2/p)$. The CM congruences come from a rational (1,1)-class on the K3 fibre at $\tau_0=i\sqrt{3/26}$ (resp. $i\sqrt{5/26}$) and from the Katz–Messing theorem.

## Contents

| Path | What it is |
|---|---|
| `manuscript/main.tex`, `manuscript/main.pdf` | **The manuscript** (28 pp.): complete arguments and references. |
| `paper/main.tex`, `paper/main.pdf` | Earlier working draft (24 pp.). It keeps experimental observations not in the manuscript: Frobenius-matrix fits, point counts, Atkin–Lehner signs, and further conjectural CM points. |
| `verification/` | Python scripts. Most use only the standard library; the point counts use numpy. |
| `verification/SCRIPTS.txt` | Which script checks which statement, and the run order. |
| `verification/IItest.py` | Checks the CM congruences (II) directly at all good $p<110$. |
| `verification/testset2.py` | Checks that the test primes detect every quadratic character unramified outside the bad set. |
| `verification/goodred.py` | Proposition 7.1: the Weierstrass model, its discriminant, the primes where the fibre configuration can change, a Jacobian check by point counts, and the character covering for the enlarged bad set. Uses `upoly.py`. |
| `verification/exactid2.py` | Checks the exact log-solution identities modulo $2^{61}-1$ to order 150. |
| `verification/testprimes/`, `*.pkl` | Cached data: test-prime runs, Frobenius rows, point counts. |
| `verification/series2*/` | The Frobenius pipeline for $x=1/18$. |

## Building

```bash
cd manuscript && latexmk -pdf main.tex
```

## The two remaining inputs

Hypothesis 5.1 has three parts: (F1) Mazur divisibility in an integral Hodge-adapted frame; (F2) specialisation of $\Phi$ to the crystalline Frobenius of the fibres; (F3) polynomiality of the first row of $\Phi$ mod $p^2$. Parts (F1) and (F2) are standard crystalline theory (Mazur; Berthelot–Ogus). By Proposition 5.5 and Theorem 3.6, (F3) follows from two statements. These are the only inputs to Theorem B that are not proved in the manuscript:

1. **Integral θ-frame at the MUM point.** Near the point of maximal unipotent monodromy $x=z=0$ (on a strict neighbourhood of the annulus $\rho<|x|,|z|<1$), the frame $(\omega,\theta_z\omega,\theta_x\omega,\theta_z^2\omega)$ is an integral basis of the crystal. This is an integrality statement for the canonical log-extension. Given it, Proposition 5.6 proves that the first Frobenius row extends analytically with $\mathbb Z_p$-coefficients. The reason: $\Phi=\widetilde U\Lambda(\widetilde U^\sigma)^{-1}$ with $\det\widetilde U$ a unit on the open polydisc, because the symbol determinant $\delta$ has $\delta(0,0)=3$. The $e_3$-periods are integral by Theorem 3.6. The first row mod $p^2$ does not depend on the choice of $e_3$, so any integral adapted frame can be used near the CM points.

2. **The MUM constant vanishes mod $p^2$.** Proposition 5.3 shows that the constant matrix $\Lambda=U^{-1}\Phi U^\sigma$ is triangular with diagonal $(1,p,p,p^2)$. Proposition 5.4 shows $\Lambda_{01}=\Lambda_{02}$, using the algebraic $I_2$ class along the level-26 curve. So a single constant remains, and the input is $\Lambda_{01}\equiv0\pmod{p^2}$.
   - **Reduced to two explicit congruences on the curve** (Proposition 7.5). Along the level-26 curve, the Frobenius first row on the rank-3 crystal is $\varphi_0+\Lambda_{01}\alpha$ mod $p^2$, with $\varphi_0,\alpha$ explicit power series. Overconvergence then gives $\Lambda_{01}\equiv0\pmod{p^2}$ as soon as (i) $\varphi_0$ is rational mod $p^2$ and (ii) $\alpha$ is not rational mod $p$. Neither condition uses (F3).
   - **Both conditions hold numerically for all $5\le p<200$, $p\ne13$** (Remark 7.6; `verification/polyrow.py`, `polyrow_out.txt`). $\varphi_0$ is a polynomial mod $p^2$ of degree exactly $2p-2$, while $\alpha$ mod $p$ has the generic Berlekamp–Massey complexity. A degree bound of order $p$ would turn these checks into proofs for each $p$.
   - **Route to a proof of (i) for all $p$:** Katz's Frobenius on the Tate curve, through $\mathcal V_3\cong\mathrm{Sym}^2H^1(E)$ for the universal curve over $X_0(26)$ (Shioda–Inose on the Picard-rank-19 fibres). The complex counterpart is proved: the mirror map along the curve is exactly the inverse Hauptmodul, $X^{-1}(t)=t+4t^3+\dots$, with no additive constant.

Given 1 and 2, Propositions 5.5–5.6 give $\phi\equiv\ell_p=(F_p,pA_p,pB_p,0)\pmod{p^2}$ exactly, so (F3) holds with the explicit polynomial row.

## Other open points

- A route to input 2: the family is Hilbert modular for $\mathbb Q(\sqrt{13})$ (Section 9.3; quadratic form $3\ell_z^2+7\ell_z\ell_x+3\ell_x^2$). An explicit identification with the Elkies–Kumar $D=13$ family would reduce input 2 to the Frobenius structure of the Mumford–Tate degeneration at the cusp.
- The period lemma used in Theorem A (cited from the GKZ literature).
- A Lean formalisation, starting with Theorem A.

## Recently proved

- Good reduction of the CM fibres (formerly Hypothesis 7.1), now Proposition 7.1.
- The MUM normalisation (old F1) is no longer assumed (Propositions 5.3–5.5).
- All-order Lucas congruences for the mirror maps, including $p$-integrality of $q_z=z e^{\mathcal A/F}$ and $q_x=x e^{\mathcal G/2F}$ (Theorem 3.6). The proof uses tails of the three-variable series $\mathfrak F=\sum c(n,i,j)X^iY^jz^n$, an analytic Lucas factorisation (Lemma 3.7) and tail continuity (Theorem 3.9).
