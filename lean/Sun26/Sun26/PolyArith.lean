/-
Sparse polynomials in three variables over `Int`, used only for the `native_decide` check of the
creative-telescoping identities (Sun26.PolyCheck).  Core Lean only.
A polynomial is an array of (exponent triple, coefficient); `norm` sorts and merges.
-/
namespace Sun26.Poly

abbrev Mono := Nat × Nat × Nat
abbrev P := Array (Mono × Int)

def monoLt (a b : Mono) : Bool :=
  a.1 < b.1 || (a.1 == b.1 && (a.2.1 < b.2.1 || (a.2.1 == b.2.1 && a.2.2 < b.2.2)))

/-- Sort by monomial, add equal monomials, drop zeros. -/
def norm (p : P) : P := Id.run do
  let q := p.qsort (fun x y => monoLt x.1 y.1)
  let mut out : P := #[]
  for (m, c) in q do
    match out.back? with
    | some (m', c') =>
      if m' == m then out := out.pop.push (m, c + c') else out := out.push (m, c)
    | none => out := out.push (m, c)
  return out.filter (fun x => x.2 != 0)

def mul (p q : P) : P := Id.run do
  let mut out : P := #[]
  for (m, c) in p do
    for (m', c') in q do
      out := out.push ((m.1 + m'.1, m.2.1 + m'.2.1, m.2.2 + m'.2.2), c * c')
  return norm out

def smul (k : Int) (p : P) : P := p.map (fun x => (x.1, k * x.2))

/-- Parse `"c a b e;c a b e;..."`. -/
def parse (s : String) : P :=
  (s.splitOn ";").toArray.filterMap fun t =>
    match (t.splitOn " ").filter (· ≠ "") with
    | [c, a, b, e] =>
      match c.toInt?, a.toNat?, b.toNat?, e.toNat? with
      | some c, some a, some b, some e => some ((a, b, e), c)
      | _, _, _, _ => none
    | _ => none

/-- `cL * A * B = cR * C * D` as polynomials. -/
def certCheck (A B C D : String) (cL cR : Int) : Bool :=
  norm (smul cL (mul (parse A) (parse B))) == norm (smul cR (mul (parse C) (parse D)))

end Sun26.Poly
