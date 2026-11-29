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
| **Proved, modulo standard crystalline theory** (Theorem B) | Sun's two congruences at **every prime where they are defined**: all $p\ge5$, $p\ne11,13$ for the first, and all $p\ge5$ for the second. The small primes are checked directly (`verification/smallp.py`). The only input is the specialisation property (F2$_C$): the crystalline Frobenius along the level-26 curve is overconvergent and specialises to the Frobenius of the fibres (base change, Berthelot–Ogus; Dwork). See Corollary 7.13. |
| **Proved** (Theorem C) | The congruence at $t=-1$ modulo $p^3$. |

Theorem B reduces to Theorem A together with the CM congruences $7T_0+22\Theta\equiv7p(-39/p)$ and $13T_0+45\Theta\equiv13p(-2/p)$. The CM congruences come from a rational (1,1)-class on the K3 fibre at $\tau_0=i\sqrt{3/26}$ (resp. $i\sqrt{5/26}$) and from the Katz–Messing theorem.

## How Theorem B is proved

The proof works along the level-26 curve, on the rank-3 crystal $\mathcal V_3$ that contains the CM class.

1. **The Frobenius constants vanish (Theorem 7.7).** $\mathcal V_3$ has the same connection as $\mathrm{Sym}^2H^1(E)$, up to an algebraic rank-one twist, for an elliptic curve $E$ over $X_0(26)$ with $j(E)=j(\tau)$. Dwork's uniqueness theorem makes the geometric Frobenius a constant multiple of the one coming from $E$. Katz's Frobenius on the Tate curve is diagonal, and the Tate parameter is exactly $X^{-1}(t)$, because the mirror map along the curve has no additive constant (Remark 9.3).
2. **The curve congruence (Theorem 7.12).** The Frobenius first row along the curve is then the symmetric square of an explicit integral rank-2 row. Restricting the all-order Lucas congruences (Proposition 3.3) and the mirror congruences (Theorem 3.6) to the curve, with transport between the two Frobenius lifts, shows that its first entry is $\equiv T_0=\sum_{k<p}S_k(t/(1+2t))t^k\pmod{p^2}$.
3. **Evaluation (Proposition 7.10).** An identity principle for overconvergent functions modulo $p^k$ carries this to the CM point. This gives $c_1T_0+\kappa\Theta\equiv p\psi(p)c_1\pmod{p^2}$, and a finite check gives $\psi=\chi_{\rm CM}$.

The manuscript also keeps a first proof through the four-dimensional Frobenius matrix (Section 7.2). It was written under Hypothesis 5.1, but Theorem 7.14 proves the polynomiality (F3) from (F2), so it too needs only (F2).

## Contents

| Path | What it is |
|---|---|
| `manuscript/main.tex`, `manuscript/main.pdf` | **The manuscript** (37 pp.): complete arguments and references. |
| `paper/main.tex`, `paper/main.pdf` | Earlier working draft (24 pp.). It keeps experimental observations not in the manuscript: Frobenius-matrix fits, point counts, Atkin–Lehner signs, and further conjectural CM points. |
| `verification/` | Python scripts. Most use only the standard library; the point counts use numpy. |
| `verification/SCRIPTS.txt` | Which script checks which statement, and the run order. |
| `verification/IItest.py` | Checks the CM congruences (II) directly at all good $p<110$. |
| `verification/testset2.py` | Checks that the test primes detect every quadratic character unramified outside the bad set. |
| `verification/goodred.py` | Proposition 7.1: the Weierstrass model, its discriminant, the primes where the fibre configuration can change, a Jacobian check by point counts, and the character covering for the enlarged bad set. Uses `upoly.py`. |
| `verification/verify_cert.py`, `certificates.txt` | Proposition 2.2: exact verification of the creative-telescoping certificates for the Picard–Fuchs operators $P_1,P_2$. `checkY.py` checks $P_iF=P_iY_1=P_iY_x=0$ to order $z^{14}$, which covers the small cases. |
| `verification/curvecong.py`, `curve_r0.py`, `curvechain.py` | Theorem 7.12 (the curve congruence (C)) and each step of its proof. |
| `verification/row4.py` | Theorem 7.14: the four-dimensional first row modulo $p^2$. |
| `verification/lam01b.py`, `polyrow.py` | Independent numerical determination of the Frobenius constant along the curve (Remark 7.9). |
| `verification/exactid2.py` | Checks the exact log-solution identities modulo $2^{61}-1$ to order 150. |
| `verification/testprimes/`, `*.pkl` | Cached data: test-prime runs, Frobenius rows, point counts. |
| `verification/series2*/` | The Frobenius pipeline for $x=1/18$. |

## Building

```bash
cd manuscript && latexmk -pdf main.tex
```

## The four-dimensional Frobenius row (Theorem 7.14)

Assuming only the specialisation property (F2) for $\Phi$ in the algebraic θ-frame, the constant matrix at the MUM point is exactly $\Lambda=\mathrm{diag}(1,p,p,p^2)$ in the basis $(y_0,y_1,y_2,y_3)$ with $y_3=\tfrac12F\,q(\log q_z,\log q_x)$, and the first row is
$$\phi\equiv\ell_p=(F_p,\ pA_p,\ pB_p,\ 0)\pmod{p^2\mathbb Z_p[[x,z]]}.$$
So (F3) is a theorem, and Hypothesis 5.1 reduces to (F2). The proof has five steps:

1. **$y_3$ is a period.** The Riemann bilinear relation gives $y_3\in V$, with $2y_0y_3=q(y_1,y_2)$, so $(J_0)_{33}=0$.
2. **$\Lambda$ is diagonal.** The $N$-relations give $\Lambda_{13}=\Lambda_{23}=0$, because $\Lambda_{01}=\Lambda_{02}=0$. Duality then gives $\Lambda_{03}=0$.
3. **An exact first-order row.** An operator $\Psi=r_0\sigma^*+r_1\sigma^*\theta_z+r_2\sigma^*\theta_x$, built from the mirror maps, maps $y_0,y_1,y_2$ exactly to $y_0,py_1,py_2$. It maps $y_3$ to $p^2y_3-\tfrac12y_0q(\Delta_1,\Delta_2)$, where $\Delta_k=\log(q_k^p/q_k^\sigma)\in p\mathbb Z_p[[x,z]]$.
4. **The correction is divisible by $p^2$.** It is $\tfrac12y_0q(\Delta)$ times an integral dual row, built from the mirror-coordinate derivation and the Picard–Fuchs operators $P_1,P_2$.
5. **Comparison with $\ell_p$.** The mirror congruences (Theorem 3.6) and the second-order Lucas congruence (Prop. 3.3) give $(r_0,r_1,r_2)\equiv(F_p,pA_p,pB_p)$.

`verification/row4.py` checks the congruence on all coefficients $x^iz^j$ with $i,j\le3p+4$, for $5\le p\le23$.

## Open points

- **Removing (F2$_C$) via the elliptic curve.** By Theorem 7.7 the rank-3 crystal along the curve has the connection of $\mathrm{Sym}^2H^1(E)\otimes\mathcal R$. Here $E$ is an elliptic curve over $X_0(26)$ with $j(E)=j(\tau)$, and $\mathcal R$ is an algebraic rank-one twist. Defining the Frobenius structure from $E$ needs only classical inputs: overconvergence of the Frobenius on $H^1$ of the universal elliptic curve (Dwork, Katz, Coleman), Katz's Tate curve, and CM theory at the CM point. Propositions 7.10 and Theorem 7.12 then apply unchanged, and Theorem B becomes unconditional. Four things remain to be checked:
  1. the descent from $X_0(26)$ to $X_0(26)^+$ by the Fricke involution, using Dwork uniqueness on the double cover;
  2. the fields of the two preimages of the CM points;
  3. the value $r^2(P_0)$ of the twist at the CM point;
  4. the resulting quadratic character on the CM line, whose ramification must lie in the test-prime set. The finite check of Theorem B can then identify it with $\chi_{\rm CM}$.

  These are explicit computations with CM values of $E_4$, $E_6$ and of the Hauptmodul at $\tau_0=i\sqrt{3/26}$, $i\sqrt{5/26}$. They need a high-precision CAS, which this environment lacks.

- **A Lean formalisation,** starting with Theorem A and the certificates of Proposition 2.2.
- **Refinements modulo $p^3$.** With $\Lambda$ diagonal and the explicit correction term $\tfrac12y_0q(\Delta)\rho$, the first row is known exactly, so the next term of Sun's congruences is accessible in principle. A proof would need Lucas congruences modulo $p^3$. The $p^2$-coefficient $D(p)=(\Sigma_1-\mathrm{RHS})/p^2\bmod p$ of Sun's first sum is tabulated for $19\le p<140$ (`verification/p3sun1.py`). An LLL search found no small relation with the Fermat quotients $q_p(2),q_p(3),q_p(11),q_p(13)$ twisted by $(\tfrac{-39}{p})$ and $(\tfrac{13}{p})$ (`fit3sun1.py`), so the next term is probably not elementary.
- **Lean.** No Lean toolchain is available in this environment, so the formalisation has not been started.

## History of the hypotheses

- Good reduction of the CM fibres (formerly a hypothesis): Proposition 7.1.
- The MUM normalisation: replaced by Propositions 5.3–5.4 and Theorem 7.7.
- All-order Lucas congruences for $F$ and the mirror maps: Proposition 3.3 and Theorem 3.6.
- The period lemma (formerly cited from GKZ theory): Lemma 2.3.
- (F1), (F3) and the θ-frame: no longer used for Theorem B (Corollary 7.13); (F3) is now proved from (F2) (Theorem 7.14).
