/-
Statement of Theorem A of the manuscript (manuscript/main.tex, Section 4), in core Lean
(no Mathlib needed, so that it builds without the Mathlib cache).

This file fixes the definitions and checks the statement numerically at a few primes
with `native_decide`.  The proof of Theorem A itself is not formalised yet: `theoremA` is
stated with `sorry`.  See lean/README.md for the plan.
-/
namespace Sun26

/-- `∑_{k < n} f k`. -/
def sumRange (n : Nat) (f : Nat → Rat) : Rat :=
  (List.range n).foldl (fun acc k => acc + f k) 0

/-- Binomial coefficient (core Lean has no `Nat.choose`). -/
def choose : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => choose n k + choose n (k + 1)

/-- Sun's polynomial `S_n(x) = ∑_{i,j ≤ n} C(n,i)^2 C(n,j)^2 C(i+j,i) x^{i+j}`. -/
def S (n : Nat) (x : Rat) : Rat :=
  sumRange (n + 1) fun i => sumRange (n + 1) fun j =>
    ((choose n i : Rat) ^ 2 * (choose n j : Rat) ^ 2 * (choose (i + j) i : Rat)) * x ^ (i + j)

/-- `S_n'(x)`, the derivative in `x`. -/
def S' (n : Nat) (x : Rat) : Rat :=
  sumRange (n + 1) fun i => sumRange (n + 1) fun j =>
    ((choose n i : Rat) ^ 2 * (choose n j : Rat) ^ 2 * (choose (i + j) i : Rat)) *
      ((i + j : Nat) : Rat) * x ^ (i + j - 1)

/-- The point `x = t/(1+2t)` of the level-26 curve. -/
def xOf (t : Rat) : Rat := t / (1 + 2 * t)

/-- The truncations `T_0, T_1, T_x` of the manuscript (equation `eq:T`). -/
def T0 (p : Nat) (t : Rat) : Rat := sumRange p fun k => S k (xOf t) * t ^ k
def T1 (p : Nat) (t : Rat) : Rat := sumRange p fun k => (k : Rat) * S k (xOf t) * t ^ k
def Tx (p : Nat) (t : Rat) : Rat := sumRange p fun k => S' k (xOf t) * t ^ k

/-- `𝓘 = (1-t)T_1 - tT_0 - t(1+t)/(1+2t) T_x`. -/
def calI (p : Nat) (t : Rat) : Rat :=
  (1 - t) * T1 p t - t * T0 p t - t * (1 + t) / (1 + 2 * t) * Tx p t

/-- `p`-integrality of a rational number. -/
def PInt (p : Nat) (a : Rat) : Prop := a.den % p ≠ 0

/-- Congruence modulo `p^k` between `p`-integral rationals: `p^k` divides the numerator of
`a - b` and `p` does not divide its denominator. -/
def ModPow (p k : Nat) (a b : Rat) : Prop :=
  (a - b).num % ((p : Int) ^ k) = 0 ∧ (a - b).den % p ≠ 0

instance (p k : Nat) (a b : Rat) : Decidable (ModPow p k a b) := by
  unfold ModPow; exact inferInstance

/-- **Theorem A** (manuscript, Section 4).  For a prime `p ≥ 5` and a `p`-integral `t` with
`1 + 2t` a `p`-adic unit,  `𝓘 ≡ -p t (1+4t)^{(p-1)/2}  (mod p^2)`. -/
theorem theoremA (p : Nat) (hp : 2 ≤ p ∧ ∀ m, m ∣ p → m = 1 ∨ m = p) (h5 : 5 ≤ p) (t : Rat)
    (ht : PInt p t) (hu : PInt p (1 / (1 + 2 * t))) :
    ModPow p 2 (calI p t) (-(p : Rat) * t * (1 + 4 * t) ^ ((p - 1) / 2)) := by
  sorry

/-! Numerical checks of the statement (they do not use `theoremA`). -/
example : ModPow 5 2 (calI 5 (1/9)) (-(5 : Rat) * (1/9) * (1 + 4 * (1/9)) ^ 2) := by native_decide
example : ModPow 7 2 (calI 7 (1/9)) (-(7 : Rat) * (1/9) * (1 + 4 * (1/9)) ^ 3) := by native_decide
example : ModPow 11 2 (calI 11 (1/16)) (-(11 : Rat) * (1/16) * (1 + 4 * (1/16)) ^ 5) := by native_decide
example : ModPow 13 2 (calI 13 (-1/3)) (-(13 : Rat) * (-1/3) * (1 + 4 * (-1/3)) ^ 6) := by native_decide
/-- A control: the statement fails modulo `p^3` at `p = 7`, `t = 1/9`. -/
example : ¬ ModPow 7 3 (calI 7 (1/9)) (-(7 : Rat) * (1/9) * (1 + 4 * (1/9)) ^ 3) := by native_decide

end Sun26
