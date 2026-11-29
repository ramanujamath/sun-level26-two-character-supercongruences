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
| **Conditional** (Theorem B) | Sun's two congruences, for $p\notin\{2,3,5,7,11,13\}$ and $p\notin\{2,3,5,7,13\}$ respectively. The only assumption is Hypothesis 5.1 on the crystalline Frobenius of the two-parameter family: (F1) Mazur divisibility in an integral Hodge-adapted frame, (F2) specialisation to the Frobenius of the fibres, (F3) polynomiality of the first row mod $p^2$. No normalisation at the MUM point is assumed: Proposition 5.3 shows $\Lambda=U^{-1}\Phi U^\sigma$ is constant and triangular with diagonal $(1,p,p,p^2)$, and Propositions 5.4–5.5 show its two remaining constants drop out mod $p^2$. Good reduction of the CM fibres is proved (Proposition 7.1). The CM character is determined unconditionally from exact sums at seven (resp. twelve) test primes. |
| **Proved** (Theorem C) | The congruence at $t=-1$ modulo $p^3$. |

Theorem B reduces to Theorem A together with the CM congruences $7T_0+22\Theta\equiv7p(-39/p)$ and $13T_0+45\Theta\equiv13p(-2/p)$. The CM congruences come from a rational (1,1)-class on the K3 fibre at $\tau_0=i\sqrt{3/26}$ (resp. $i\sqrt{5/26}$) and from the Katz–Messing theorem.

## Contents

| Path | What it is |
|---|---|
| `manuscript/main.tex`, `manuscript/main.pdf` | **The manuscript** (18 pp.): complete arguments and references. |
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

## Open points

- Hypothesis 5.1 itself. (F1) Mazur divisibility and (F2) specialisation are standard. For (F3) polynomiality, Proposition 5.5 together with the now-proved Theorem 3.6 shows: (F3) follows from (i) the analytic extension of the first Frobenius row across the MUM point and (ii) $\Lambda_{01}\equiv\Lambda_{02}\equiv0\pmod{p^2}$.
- **New theorems (Section 3.5):** all-order Lucas congruences for the mirror maps (Theorem 3.6), including $p$-integrality of $q_z=z e^{\mathcal A/F}$ and $q_x=x e^{\mathcal G/2F}$, proved via tails $T_{p^k}\mathfrak F$ of the three-variable series $\mathfrak F=\sum c(n,i,j)X^iY^jz^n$, an analytic Lucas factorisation $c(N_0+pN_1)=\Xi_{N_0}(N_1)c(N_1)$ with $\Xi_{N_0}$ a restricted power series (Lemma 3.7), and a joint induction (Theorem 3.9, tail continuity).
- The constants $\Lambda_{01},\Lambda_{02}$: expected to vanish (Beukers–Vlasenko analogue, mixed Tate heuristic, mirror map = inverse Hauptmodul along the curve). Their complex counterpart vanishes: along the level-26 curve the mirror map is the inverse Hauptmodul, $t\,e^{\mathcal A/F}=X^{-1}(t)=t+4t^3+4t^4+42t^5+\dots$.
- Structural: the family is Hilbert modular for $\mathbb Q(\sqrt{13})$ (Section 9.3; quadratic form $3\ell_z^2+7\ell_z\ell_x+3\ell_x^2$). An explicit identification with the Elkies–Kumar $D=13$ family would give geometric meaning to everything above.
- A Lean formalisation, starting with Theorem A.

Hypothesis 7.1 of an earlier version (good reduction of the CM fibres) is now Proposition 7.1, and the MUM normalisation (old F1) has been removed.
