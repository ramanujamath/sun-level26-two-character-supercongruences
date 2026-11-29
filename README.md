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
| **Proved** (Theorem B) | Sun's two congruences at **every prime where they are defined**: all $p\ge5$, $p\ne11,13$ for the first, and all $p\ge5$ for the second. The general argument covers $p\notin\{2,3,5,7,11,13\}$, resp. $p\notin\{2,3,5,13,17\}$; the rest are checked directly (`verification/smallp.py`). The former hypothesis (F2$_C$) on the K3 family is no longer used: the Frobenius structure now comes from an explicit elliptic curve over $X_0(26)$ (Proposition 7.15). See Corollary 7.20. |
| **Proved** (Theorem C) | The congruence at $t=-1$ modulo $p^3$. |

Theorem B reduces to Theorem A together with the CM congruences $7T_0+22\Theta\equiv7p(-39/p)$ and $13T_0+45\Theta\equiv13p(-2/p)$. The CM congruences come from a rational (1,1)-class on the K3 fibre at $\tau_0=i\sqrt{3/26}$ (resp. $i\sqrt{5/26}$) and from the Katz–Messing theorem.

## How Theorem B is proved

The proof works along the level-26 curve, on the rank-3 crystal $\mathcal V_3$ that contains the CM class. Section 7.4 and Proposition 7.15 are new.

1. **An elliptic curve with the same crystal (Section 7.4).** The $t$-line is $C=X_0(26)/\langle W_2,W_{13}\rangle$ (the quotient by all Atkin–Lehner involutions, degree 4), and $\mathbb Q(X_0(26))=\mathbb Q(t,\sqrt{1+4t},\sqrt{k(t)})$ with $k=1-2t-15t^2-16t^3$. Put $\mathsf h=\theta_qX/X$ and $E_{\mathsf h}: Y^2=4X^3-\frac{E_4}{12\mathsf h^2}X+\frac{E_6}{216\mathsf h^3}$ over $X_0(26)$. Then $\iota(\omega_E^2)=\frac{\sqrt g}{1+2t}\omega$ is a horizontal isomorphism $\mathrm{Sym}^2H^1(E_{\mathsf h})\cong\pi^*\mathcal V_3$, with no twist (Lemma 7.9), because the holomorphic period along the curve is $Z=\mathsf h/\sqrt g$ (checked to $q^{30}$).
2. **The elliptic Frobenius structure (Proposition 7.15).** $E_{\mathsf h}$ is an abelian scheme over $X_0(26)$ minus the points over $t\in\{0,\infty,-\tfrac12,-\tfrac14\}$ and the zeros of $k$, so its Frobenius structure is classical (Dwork, Katz, Étesse). On every cusp disc $E_{\mathsf h}$ is exactly $\mathrm{Tate}(q^d)$, so Katz gives the constant matrix $\mathrm{diag}(1,p,p^2)$ at all four cusps. Dwork uniqueness then shows that the structure descends from $X_0(26)$ to $C$.
3. **The curve congruence (Theorem 7.19).** The first row of this Frobenius structure is an explicit power series. The all-order Lucas congruences (Proposition 3.3) and the mirror congruences (Theorem 3.6), restricted to the curve, show that its first entry is $\equiv T_0=\sum_{k<p}S_k(t/(1+2t))t^k\pmod{p^2}$.
4. **Evaluation (Proposition 7.17).** An identity principle for overconvergent functions carries this to the CM point. There the Frobenius is that of a summand of $\mathrm{Res}_{F/\mathbb Q}(E'\times E')$, where $E'$ has CM by $\mathbb Q(\sqrt{-78})$, resp. $\mathbb Q(\sqrt{-130})$, and $F=\mathbb Q(\sqrt2,\sqrt{13})$, resp. $\mathbb Q(\sqrt5,\sqrt{13})$. It acts on the CM class by $p\psi(p)$, with $\psi\in\chi_K\cdot\mathrm{Gal}(F/\mathbb Q)^\vee$: four candidates, unramified outside $\{2,3,13\}$, resp. $\{2,5,13\}$. The computed values of (II) at $p=19,29$, resp. $19,23$, single out $\psi=(\tfrac{-39}{\cdot})$, resp. $(\tfrac{-2}{\cdot})$.

The manuscript also keeps a first proof through the four-dimensional Frobenius matrix (Section 7.2). That proof, and Theorems 7.10 and 7.21 on the four-dimensional structure, still assume the specialisation property (F2) for the K3 family. Theorem B does not depend on them.

### Checks a referee should make most carefully

1. **Proposition 7.15, Steps 4–5** (the CM point). The descended Frobenius at $P_0$ is identified with crystalline Frobenius on a summand $eM$ of $H^2(B\times B)$, $B=\mathrm{Res}_{F/\mathbb Q}E'$. The idempotent $e$ is an explicit algebraic correspondence: by Lemma 7.14, its blocks are rational multiples of $\mathrm{Sym}^2$ of Atkin–Lehner isogenies. The eigenvalue $p\psi(p)$ comes from a divisor $Z$ spanning the 1-dimensional space of algebraic classes in $eM$, with $\sigma Z=\psi(\sigma)Z$, and from $F(\mathrm{cl}\,\bar Z)=p\,\mathrm{cl}\,\bar Z$ for the absolute Frobenius. This is now written out in full; it is the step most worth checking.
2. **The overconvergence input**: Étesse, Ann. Sci. ÉNS 35 (2002), Théorème 7 (abelian scheme over a smooth separated base in characteristic $p$, $V=\mathbb Z_p$, $e=1\le p-1$) gives the overconvergent $F$-isocrystal $R^1f_{\rm rig*}$; Théorème 1 there (étale descent) matches the descent step. A referee should confirm the identification of the rigid structure with Dwork's Frobenius structure for the lift $t\mapsto t^p$ on the weakly complete ring, and base change at points [Berthelot–Ogus].
3. **Proposition 7.15, Step 3** (descent): Dwork uniqueness on the connected $\mathcal U'$ (irreducibility via Borel density), and the comparison of constants on the four cusp discs, where the Tate parameter is exactly $q^d$. The sign of Katz's normalisation does not matter, because it squares away in $\mathrm{Sym}^2$.
4. **Lemma 7.7**: the hyperelliptic model is now proved by the valence formula (a nonzero form would vanish to order at most $22$ at $\infty$, but it vanishes to order $80$). The period identity follows from uniqueness of the normalised holomorphic solution. The norm formula $N(\Delta/\mathsf h^6)=2^{12}13^{12}t^{42}/g^{12}$ is proved from the divisor and three $q$-coefficients. Lemma 7.13 now uses this exact norm, not numerical recognition.

## Contents

| Path | What it is |
|---|---|
| `manuscript/main.tex`, `manuscript/main.pdf` | **The manuscript** (40 pp.): complete arguments and references. |
| `paper/main.tex`, `paper/main.pdf` | Earlier working draft (24 pp.). It keeps experimental observations not in the manuscript: Frobenius-matrix fits, point counts, Atkin–Lehner signs, and further conjectural CM points. |
| `verification/` | Python scripts. Most use only the standard library; the point counts use numpy. |
| `verification/SCRIPTS.txt` | Which script checks which statement, and the run order. |
| `verification/ellfrob.py`, `ellfrob_out.txt` | Section 7.4, Lemma 7.13 and Proposition 7.15: Atkin–Lehner structure of $X_0(26)$, the hyperelliptic model, $Z=\mathsf h/\sqrt g$, the model $E_{\mathsf h}$ and its cusps, the preimage fields, CM values, twists, and the four candidate characters. Needs mpmath and cypari2. |
| `lean/` | Lean 4 + Mathlib project: Theorem A stated, certificate identities of Proposition 2.2 checked (see `lean/README.md`). |
| `verification/IItest.py` | Checks the CM congruences (II) directly at all good $p<110$. |
| `verification/testset2.py` | Checks that the test primes detect every quadratic character unramified outside the bad set. |
| `verification/goodred.py` | Proposition 7.1: the Weierstrass model, its discriminant, the primes where the fibre configuration can change, a Jacobian check by point counts, and the character covering for the enlarged bad set. Uses `upoly.py`. |
| `verification/verify_cert.py`, `certificates.txt` | Proposition 2.2: exact verification of the creative-telescoping certificates for the Picard–Fuchs operators $P_1,P_2$. `checkY.py` checks $P_iF=P_iY_1=P_iY_x=0$ to order $z^{14}$, which covers the small cases. |
| `verification/curvecong.py`, `curve_r0.py`, `curvechain.py` | Theorem 7.19 (the curve congruence (C)) and each step of its proof. |
| `verification/row4.py` | Theorem 7.21: the four-dimensional first row modulo $p^2$. |
| `verification/lam01b.py`, `polyrow.py` | Independent numerical determination of the Frobenius constant along the curve (Remark 7.9). |
| `verification/exactid2.py` | Checks the exact log-solution identities modulo $2^{61}-1$ to order 150. |
| `verification/testprimes/`, `*.pkl` | Cached data: test-prime runs, Frobenius rows, point counts. |
| `verification/series2*/` | The Frobenius pipeline for $x=1/18$. |

## Building

```bash
cd manuscript && latexmk -pdf main.tex
```

## The four-dimensional Frobenius row (Theorem 7.21)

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

- **Inputs from the companion paper**: Prop. 4.1 and Lemma 4.5 of [Jha26] (modularity along the curve, $\theta Z$ at the CM points) are used through Propositions 6.1–6.2.
- **The four-dimensional structure** (Theorems 7.10 and 7.21, the first proof) remains conditional on (F2) for the K3 family. The elliptic method does not reach the 4-dimensional crystal.
- **The Lean formalisation** (`lean/`, see `lean/README.md`) has been started. Theorem A is stated in Lean and checked numerically. The $P_1$ certificate of Proposition 2.2 is kernel-checked by `ring`, and both certificates are checked by `native_decide`. The telescoping step from the certificates to $P_iF=0$, and everything after it, is not yet formalised.
- **Refinements modulo $p^3$.** With $\Lambda$ diagonal and the explicit correction term $\tfrac12y_0q(\Delta)\rho$, the first row is known exactly, so the next term of Sun's congruences is accessible in principle. A proof would need Lucas congruences modulo $p^3$. The $p^2$-coefficient $D(p)=(\Sigma_1-\mathrm{RHS})/p^2\bmod p$ of Sun's first sum is tabulated for $19\le p<140$ (`verification/p3sun1.py`). An LLL search found no small relation with the Fermat quotients $q_p(2),q_p(3),q_p(11),q_p(13)$ twisted by $(\tfrac{-39}{p})$ and $(\tfrac{13}{p})$ (`fit3sun1.py`), so the next term is probably not elementary.

## History of the hypotheses

- Good reduction of the CM fibres (formerly a hypothesis): Proposition 7.1.
- The MUM normalisation: replaced by Propositions 5.3–5.4 and Theorem 7.10.
- All-order Lucas congruences for $F$ and the mirror maps: Proposition 3.3 and Theorem 3.6.
- The period lemma (formerly cited from GKZ theory): Lemma 2.3.
- (F1), (F3) and the θ-frame: no longer used for Theorem B (Corollary 7.20); (F3) is now proved from (F2) (Theorem 7.21).
- The specialisation property (F2$_C$) for the K3 family along the curve: replaced by the Frobenius structure of the elliptic curve $E_{\mathsf h}$ over $X_0(26)$ (Section 7.4, Proposition 7.15). Theorem B is now unconditional.
