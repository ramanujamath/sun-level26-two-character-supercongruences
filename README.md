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
| **Conditional** (Theorem B) | Sun's two congruences, for $p\notin\{2,3,5,7,11,13\}$ and $p\notin\{2,3,5,7,13\}$ respectively. The only assumption is Hypothesis 5.1 (Frobenius structure: MUM normalisation, Mazur divisibility, specialisation, polynomiality). Good reduction of the CM fibres is proved (Proposition 7.1) from an explicit Weierstrass model with fibres $4I_1+2I_2+I_4+2I_6$. The CM character is then determined unconditionally from exact sums at seven (resp. twelve) test primes. |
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

- The normalisation (F1). Proposition 5.3 shows that, given (F2)–(F4), the matrix $\Lambda=U^{-1}\Phi U^\sigma$ is automatically constant and triangular with diagonal $(1,p,p,p^2)$; $\Lambda_{00}=1$ follows from the pairing and the Hasse–Witt congruence. What remains is two constants: the constant terms of $\Phi_{01},\Phi_{02}$ must vanish mod $p^2$. These are the two-parameter analogues of the $\alpha_1$ of Beukers–Vlasenko (arXiv:2109.10427, Dwork crystals III Prop. 7.7), whose vertex-coefficient argument would give $0$ here, since all vertex coefficients of $\Lambda_x$ are the monomials $1,x,x^2$. Carrying it out needs the second Hasse–Witt decomposition of the Dwork crystal over $\mathbb Z_p[[x,z]]$.
- New structural fact (Section 9.3): the two-parameter Picard–Fuchs system has indicial ideal $(\theta_x^2-6\theta_z\theta_x+6\theta_z^2,\ \theta_z(6\theta_x-7\theta_z))$ and quadratic log solution $\tfrac12F(3\ell_z^2+7\ell_z\ell_x+3\ell_x^2)+\dots$, of discriminant $13$. So the family is Hilbert modular for $\mathbb Q(\sqrt{13})$ (expected: the Elkies–Kumar $D=13$ family), and the level-26 curve is a modular curve on it. An explicit identification with the Elkies–Kumar model and its $q$-expansion at the cusp would reduce (F1) to the classical Frobenius structure of the Mumford–Tate degeneration (Remark 9.2).
- The polynomiality (F4) of the first Frobenius row mod $p^2$.
- A Lean formalisation, starting with Theorem A.

Hypothesis 7.1 of the earlier version (good reduction of the CM fibres) is now Proposition 7.1.
