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
| **Conditional** (Theorem B) | Sun's two congruences, for $p\notin\{2,3,5,7,11,13\}$ and $p\notin\{2,3,5,7,13\}$ respectively, assuming the specialisation property (F2) of the crystalline Frobenius $\Phi$ of the two-parameter family. Apart from standard crystalline facts, this now needs **only (F2)**, the standard specialisation property of crystalline Frobenius (Corollary 7.10). See below. Everything else is proved: good reduction of the CM fibres (Proposition 7.1); the CM character, determined from exact sums at seven (resp. twelve) test primes; the structure of $\Phi$ at the MUM point (Proposition 5.3); and the all-order Lucas congruences for $F$ and the mirror maps (Proposition 3.3, Theorem 3.6). |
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

## The four-dimensional route (no longer needed for Theorem B)

Hypothesis 5.1 has three parts: (F1) Mazur divisibility in an integral Hodge-adapted frame; (F2) specialisation of $\Phi$ to the crystalline Frobenius of the fibres; (F3) polynomiality of the first row of $\Phi$ mod $p^2$. Parts (F1) and (F2) are standard crystalline theory (Mazur; Berthelot–Ogus). By Proposition 5.5 and Theorem 3.6, (F3) follows from two statements. Statement 2 is now proved (Theorem 7.5), so statement 1 is the only input to Theorem B that the manuscript does not prove:

1. **Integral θ-frame at the MUM point.** Near the point of maximal unipotent monodromy $x=z=0$ (on a strict neighbourhood of the annulus $\rho<|x|,|z|<1$), the frame $(\omega,\theta_z\omega,\theta_x\omega,\theta_z^2\omega)$ is an integral basis of the crystal. This is an integrality statement for the canonical log-extension. Given it, Proposition 5.6 proves that the first Frobenius row extends analytically with $\mathbb Z_p$-coefficients. The reason: $\Phi=\widetilde U\Lambda(\widetilde U^\sigma)^{-1}$ with $\det\widetilde U$ a unit on the open polydisc, because the symbol determinant $\delta$ has $\delta(0,0)=3$. The $e_3$-periods are integral by Theorem 3.6. The first row mod $p^2$ does not depend on the choice of $e_3$, so any integral adapted frame can be used near the CM points.

2. **The MUM constant vanishes — proved (Theorem 7.5) for all $p\ge5$, $p\ne13$.**
   - Proposition 5.3 shows that $\Lambda=U^{-1}\Phi U^\sigma$ is triangular with diagonal $(1,p,p,p^2)$.
   - Proposition 5.4 uses the algebraic $I_2$ class to show $\Lambda_{01}=\Lambda_{02}$.
   - Theorem 7.5 shows $\Lambda_{01}=0$ exactly, as follows. Along the level-26 curve, the rank-3 crystal has the same connection as $\mathrm{Sym}^2H^1(E)$ up to an algebraic rank-one twist, where $E$ is an elliptic curve over $X_0(26)$ with $j(E)=j(\tau)$. The twist is algebraic because $\Phi^2/E_4$ is a modular function. By Dwork's uniqueness theorem for Frobenius structures on irreducible equations, the geometric Frobenius is a constant multiple of the one coming from $E$. Katz's description of Frobenius on the Tate curve makes the latter diagonal. This needs the Tate parameter at the cusp to be exactly $X^{-1}(t)$, i.e. the mirror map along the curve has no additive constant (Remark 9.3).
   - The prime range comes from Step 4 of the proof. For $p\ge5$, $p\ne13$, nothing degenerates on the residue disc of the cusp: $X_0(26)$, the model of $E$, the twist $r^2=(qX'/X)^2E_4^2/(gE_6^2)$, and both Wronskians are units there.
   - Independent numerical confirmation for all $5\le p<200$, $p\ne13$ (Proposition 7.9, Remark 7.10): along the curve, the Frobenius first row is a polynomial mod $p^2$ of degree exactly $2p-2$ for $\Lambda_{01}\equiv0$, and not rational for $\Lambda_{01}\equiv p$ (`verification/polyrow.py`, `polyrow_out.txt`).

Given 1 and 2, Propositions 5.5–5.6 give $\phi\equiv\ell_p=(F_p,pA_p,pB_p,0)\pmod{p^2}$ exactly, so (F3) holds with the explicit polynomial row.

## The curve route: Theorem B from (F2) alone (Proposition 7.7, Theorem 7.9, Corollary 7.10)

Theorem B only uses the class $\lambda=c_1\omega+\kappa\nabla_{\theta_t}\omega$, which lies in the rank-3 crystal along the level-26 curve. The Frobenius constants there vanish (Theorem 7.5). So the Frobenius first row along the curve, in the frame $(\omega,\nabla_{\theta_t}\omega,\nabla^2_{\theta_t}\omega)$ and with the lift $t\mapsto t^p$, is an explicit power series $(\varphi_0,\varphi_1,\varphi_2)$.

- **Proposition 7.7.** (F2) and the congruence (C) imply Sun's congruences. (C) says: $\varphi_0\equiv T_0=\sum_{k<p}S_k(t/(1+2t))t^k\pmod{p^2}$, $\varphi_1\equiv0\pmod p$ and $\varphi_2\equiv0\pmod{p^2}$. The ingredients are bounded denominators in the algebraic frame, the identity principle for $R^\dagger/p^k$, the sign $\Lambda_{00}=1$ from Hasse–Witt, and evaluation at the CM point.
- **Theorem 7.9 proves (C) for all $p\ge5$.** The proof has four steps:
  1. Restrict the all-order second-order Lucas congruence (Prop. 3.3) to the curve. Transport from $(x(t)^p,t^p)$ to $(x(t^p),t^p)$ with displacement $\delta=\log((1+2t)^p/(1+2t^p))\in p\mathbb Z_p[[t]]$. Eliminate $\theta_x$ with $\mathcal LF=0$.
  2. Restrict the mirror congruences (Theorem 3.6) for $q_z$ and $q_x$ to the curve. Both restrict to $q=X^{-1}(t)$, because $y_1-y_2$ vanishes there. Solving the resulting $2\times2$ system, whose determinant is a Jacobian unit, gives $A_p\equiv T_0(\Delta/p)/(\theta L)^\sigma$ and $B_p-uT_0\equiv A_p/(1+2t^p)\pmod p$.
  3. Together these give $y\equiv T_0\bigl(y^\sigma+\Delta(\theta y)^\sigma/(\theta L)^\sigma\bigr)\pmod{p^2}$, with $\Delta=\log(q^p/q^\sigma)$.
  4. The row is the symmetric square of the explicit rank-2 row $\psi_1=f\Delta/(f^\sigma(\theta L)^\sigma)\in p\mathbb Z_p[[t]]$, $\psi_0=(f-\psi_1(\theta f)^\sigma)/f^\sigma$, with $f=Z^{1/2}$. This gives the shape of (C), and step 3 gives its first entry.
- **Corollary 7.10.** Theorem B holds assuming only (F2).
- **Checks.** `verification/curvecong.py` checks (C) directly for $5\le p\le 97$. `verification/curve_r0.py` and `curvechain.py` check every intermediate congruence of the proof for $5\le p\le 43$.

Inputs 1 and the earlier hypotheses (F1), (F3) are no longer needed for Theorem B. They remain of interest for the four-dimensional Frobenius.

## Other open points

- Input 1 via pole-order bounds (a possible bypass for large $p$). Theorem B only needs the class $\lambda=c_1\omega+\kappa\nabla_{\theta_t}\omega$, which lies in the rank-3 crystal along the curve. That crystal is now identified with a twisted $\mathrm{Sym}^2H^1(E)$ (Theorem 7.5), which has an explicit integral structure. Its Frobenius matrix modulo $p^2$ is a rational function whose pole orders are bounded linearly in $p$ (Kedlaya–Tuitman). The computation near the MUM point gives this matrix modulo $t^{p^2}$. If the comparison with the truncated sums $T_0,\Theta$ can be made without (F3), then for $p$ beyond an explicit bound agreement modulo $t^{p^2}$ forces an identity of rational functions, which can be evaluated at the CM point. Smaller $p$ are covered by the direct computation in `IItest.py`. Not yet carried out.
- Input 1 via Dwork crystals. Write $S_n(x)=\mathrm{CT}_{u,v,w}\,Q^n$ with $Q=(1+u)(1+x(1+w)/u)(1+v)(1+x(1+w)/(wv))$, so that $F=\mathrm{CT}\,1/(1-zQ)$. Beukers–Vlasenko's $k$-th Hasse–Witt decomposition (Dwork crystals III, Thm 4.2 and Cor 5.9) applies to any Laurent polynomial. With $k=2$ it would give the Frobenius on $\langle\omega,\theta_z\omega,\theta_x\omega\rangle$ modulo $p^2$, with entries in the completion of $\mathbb Z_p[x,z]$ localised at the Hasse–Witt determinants $hw^{(1)},hw^{(2)}$, without geometry. Two limitations: their excellent-lift results are one-parameter only (completely symmetric $g$), and the localisation fails at supersingular CM points. So this would cover the ordinary primes only.
- Input 1 along the curve: both CM points lie on the level-26 curve, where the rank-3 crystal is now identified with $\mathrm{Sym}^2H^1(E)$ up to twist. An integral frame there is explicit (Katz). Whether the $\theta_x$-direction needed for Theorem B can be controlled from this is open.
- The period lemma used in Theorem A (cited from the GKZ literature).
- A Lean formalisation, starting with Theorem A.

## Recently proved

- Good reduction of the CM fibres (formerly Hypothesis 7.1), now Proposition 7.1.
- The MUM normalisation (old F1) is no longer assumed (Propositions 5.3–5.5).
- All-order Lucas congruences for the mirror maps, including $p$-integrality of $q_z=z e^{\mathcal A/F}$ and $q_x=x e^{\mathcal G/2F}$ (Theorem 3.6). The proof uses tails of the three-variable series $\mathfrak F=\sum c(n,i,j)X^iY^jz^n$, an analytic Lucas factorisation (Lemma 3.7) and tail continuity (Theorem 3.9).
