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
| **Proved** (Theorem A) | For $p\ge5$ and any $t$ with $1+2t$ a $p$-adic unit, $\mathcal I=(1-t)T_1-tT_0-\frac{t(1+t)}{1+2t}T_x\equiv -p\,t\,(1+4t)^{(p-1)/2}\pmod{p^2}$. This yields the second character $((1+4t)/p)$. The period lemma it uses is now proved (Lemma 2.3, via explicit creative-telescoping certificates, Proposition 2.2). |
| **Proved, modulo standard crystalline theory** (Theorem B) | Sun's two congruences, for $p\notin\{2,3,5,7,11,13\}$ and $p\notin\{2,3,5,7,13\}$ respectively. The only input is the specialisation property (F2$_C$): the crystalline Frobenius along the level-26 curve is overconvergent and specialises to the Frobenius of the fibres (base change, Berthelot–Ogus; Dwork). See Corollary 7.13. |
| **Proved** (Theorem C) | The congruence at $t=-1$ modulo $p^3$. |

Theorem B reduces to Theorem A together with the CM congruences $7T_0+22\Theta\equiv7p(-39/p)$ and $13T_0+45\Theta\equiv13p(-2/p)$. The CM congruences come from a rational (1,1)-class on the K3 fibre at $\tau_0=i\sqrt{3/26}$ (resp. $i\sqrt{5/26}$) and from the Katz–Messing theorem.

## How Theorem B is proved

The proof works along the level-26 curve, on the rank-3 crystal $\mathcal V_3$ that contains the CM class.

1. **The Frobenius constants vanish (Theorem 7.7).** $\mathcal V_3$ has the same connection as $\mathrm{Sym}^2H^1(E)$, up to an algebraic rank-one twist, for an elliptic curve $E$ over $X_0(26)$ with $j(E)=j(\tau)$. Dwork's uniqueness theorem makes the geometric Frobenius a constant multiple of the one coming from $E$. Katz's Frobenius on the Tate curve is diagonal, and the Tate parameter is exactly $X^{-1}(t)$, because the mirror map along the curve has no additive constant (Remark 9.3).
2. **The curve congruence (Theorem 7.12).** The Frobenius first row along the curve is then the symmetric square of an explicit integral rank-2 row. Restricting the all-order Lucas congruences (Proposition 3.3) and the mirror congruences (Theorem 3.6) to the curve, with transport between the two Frobenius lifts, shows that its first entry is $\equiv T_0=\sum_{k<p}S_k(t/(1+2t))t^k\pmod{p^2}$.
3. **Evaluation (Proposition 7.10).** An identity principle for overconvergent functions modulo $p^k$ carries this to the CM point. This gives $c_1T_0+\kappa\Theta\equiv p\psi(p)c_1\pmod{p^2}$, and a finite check gives $\psi=\chi_{\rm CM}$.

The manuscript also keeps a first proof through the four-dimensional Frobenius matrix (Section 7.2). It assumes Hypothesis 5.1, including the polynomiality (F3), and is no longer needed.

## Contents

| Path | What it is |
|---|---|
| `manuscript/main.tex`, `manuscript/main.pdf` | **The manuscript** (35 pp.): complete arguments and references. |
| `paper/main.tex`, `paper/main.pdf` | Earlier working draft (24 pp.). It keeps experimental observations not in the manuscript: Frobenius-matrix fits, point counts, Atkin–Lehner signs, and further conjectural CM points. |
| `verification/` | Python scripts. Most use only the standard library; the point counts use numpy. |
| `verification/SCRIPTS.txt` | Which script checks which statement, and the run order. |
| `verification/IItest.py` | Checks the CM congruences (II) directly at all good $p<110$. |
| `verification/testset2.py` | Checks that the test primes detect every quadratic character unramified outside the bad set. |
| `verification/goodred.py` | Proposition 7.1: the Weierstrass model, its discriminant, the primes where the fibre configuration can change, a Jacobian check by point counts, and the character covering for the enlarged bad set. Uses `upoly.py`. |
| `verification/verify_cert.py`, `certificates.txt` | Proposition 2.2: exact verification of the creative-telescoping certificates for the Picard–Fuchs operators $P_1,P_2$. `checkY.py` checks $P_iF=P_iY_1=P_iY_x=0$ to order $z^{14}$, which covers the small cases. |
| `verification/curvecong.py`, `curve_r0.py`, `curvechain.py` | Theorem 7.12 (the curve congruence (C)) and each step of its proof. |
| `verification/lam01b.py`, `polyrow.py` | Independent numerical determination of the Frobenius constant along the curve (Remark 7.9). |
| `verification/exactid2.py` | Checks the exact log-solution identities modulo $2^{61}-1$ to order 150. |
| `verification/testprimes/`, `*.pkl` | Cached data: test-prime runs, Frobenius rows, point counts. |
| `verification/series2*/` | The Frobenius pipeline for $x=1/18$. |

## Building

```bash
cd manuscript && latexmk -pdf main.tex
```

## Open points

- **The four-dimensional Frobenius.** (F3), equivalently the integrality of the θ-frame $(\omega,\theta_z\omega,\theta_x\omega,\theta_z^2\omega)$ at the MUM point, is no longer needed for Theorem B. It would give the full first row $\phi\equiv\ell_p=(F_p,pA_p,pB_p,0)\pmod{p^2}$ of the two-parameter family. Possible routes: Beukers–Vlasenko's $k$-th Hasse–Witt decomposition (ordinary primes only), or pole-order bounds of Kedlaya–Tuitman.
- **A Lean formalisation,** starting with Theorem A and the certificates of Proposition 2.2.

## History of the hypotheses

- Good reduction of the CM fibres (formerly a hypothesis): Proposition 7.1.
- The MUM normalisation: replaced by Propositions 5.3–5.4 and Theorem 7.7.
- All-order Lucas congruences for $F$ and the mirror maps: Proposition 3.3 and Theorem 3.6.
- The period lemma (formerly cited from GKZ theory): Lemma 2.3.
- (F1), (F3) and the θ-frame: no longer used for Theorem B (Corollary 7.13).
