import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

/-! Finite consequences for a relay with one comparison per opportunity.
The hypotheses refer to conditional means on the same preparation. -/
namespace MamenasVisser.ConformalFlight

/-- Conditioning a first passage on success or retry gives its next-step recursion. -/
theorem firstOpportunity (b p j : ℝ) :
    p * b + (1-p)*(b+j) = b + (1-p)*j := by ring

/-- A fixed mean comoving length identifies the conformal exposure of a single service. -/
theorem sameLength {b p χ : ℝ} (rec : χ = b + (1-p)*χ) : b = p*χ := by
  linarith only [rec]

/-- Repeat the identification on two routes at two opportunities. -/
theorem routeCrossProduct {b c p q r s x y : ℝ}
    (hx : x ≠ 0) (hy : y ≠ 0)
    (h₁ : b=p*x) (h₂ : c=q*x) (h₃ : b=r*y) (h₄ : c=s*y) :
    p*s = r*q := by
  have h : (p*s-r*q)*(x*y)=0 := by
    calc
      (p*s-r*q)*(x*y) = (p*x)*(s*y)-(r*y)*(q*x) := by ring
      _ = 0 := by rw [← h₁, ← h₄, ← h₃, ← h₂]; ring
  exact sub_eq_zero.mp ((mul_eq_zero.mp h).resolve_right (mul_ne_zero hx hy))

/-- Allow a relative error e in each of the two mean lengths on the same link. -/
theorem exposureBounds {b p χ e j k : ℝ} (hp : p ≤ 1)
    (rec : j = b+(1-p)*k)
    (jl : (1-e)*χ ≤ j) (jh : j ≤ (1+e)*χ)
    (kl : (1-e)*χ ≤ k) (kh : k ≤ (1+e)*χ) :
    (p-e*(2-p))*χ ≤ b ∧ b ≤ (p+e*(2-p))*χ := by
  have m₁ := mul_le_mul_of_nonneg_left kl (sub_nonneg.mpr hp)
  have m₂ := mul_le_mul_of_nonneg_left kh (sub_nonneg.mpr hp)
  constructor
  · nlinarith only [jl, m₂, rec]
  · nlinarith only [jh, m₁, rec]

/-- Finite intervals on the same route must span the same conformal time in mean. -/
theorem twoSignals {recv₁ recv₂ emit₁ emit₂ χ : ℝ}
    (h₁ : recv₁ - emit₁ = χ) (h₂ : recv₂ - emit₂ = χ) :
    recv₂ - recv₁ = emit₂ - emit₁ := by linarith

/-- The two material sectors are two disjoint triplets in the native comparison. -/
def sharp (s : Bool) (v : Fin 3 → ℂ) (i : Bool × Fin 3) : ℂ :=
  if i.1 = s then v i.2 else 0

theorem crossInner {s t : Bool} (hst : s ≠ t) (v w : Fin 3 → ℂ) :
    (∑ i : Bool × Fin 3, star (sharp s v i) * sharp t w i) = 0 := by
  apply Finset.sum_eq_zero
  intro i _
  by_cases h : i.1 = s
  · simp [sharp, h, hst]
  · simp [sharp, h]

/-- The inspector of an opposite-sector SWAP record cannot read the sender's polarization. -/
theorem crossMinus {s t : Bool} (hst : s ≠ t) (v w : Fin 3 → ℂ) :
    (1 - Complex.normSq (∑ i : Bool × Fin 3, star (sharp s v i) * sharp t w i))/2 =
    (1/2 : ℝ) := by
  rw [crossInner hst v w]
  norm_num

def pairRepair {I X K : Type*} [DecidableEq I] (a b : I)
    (left right : K → X → X) (record : K) (read : I → X) (i : I) : X :=
  if i = a then left record (read i) else
  if i = b then right record (read i) else read i

/-- A two-port repair cannot move an intervention across an insensitive cut.
Records entirely inside the component may differ. -/
theorem cutStep {I X K : Type*} [DecidableEq I] (a b : I) (S : Set I)
    (L R : K → X → X) {u v : I → X} {p q : K}
    (agree : ∀ i, i ∉ S → u i = v i)
    (heard : (a ∉ S ∨ b ∉ S) → p = q) :
    ∀ i, i ∉ S → pairRepair a b L R p u i = pairRepair a b L R q v i := by
  intro i hi
  have hi' := agree i hi
  by_cases ha : i = a
  · subst i
    simp [pairRepair, hi', heard (Or.inl hi)]
  · by_cases hb : i = b
    · subst i
      simp [pairRepair, ha, hi', heard (Or.inr hi)]
    · simp [pairRepair, ha, hb, hi']

/-- Per-service outside agreement propagates to every finite stage of two coupled histories. -/
theorem finiteOutside {X Y : Type*} (read : X → Y) (u v : ℕ → X)
    (start : read (u 0) = read (v 0))
    (service : ∀ n, read (u n) = read (v n) → read (u (n+1)) = read (v (n+1))) :
    ∀ n, read (u n) = read (v n) := by
  intro n
  induction n with
  | zero => exact start
  | succ n ih => exact service n ih

assert_no_sorry firstOpportunity
assert_no_sorry sameLength
assert_no_sorry routeCrossProduct
assert_no_sorry exposureBounds
assert_no_sorry twoSignals
assert_no_sorry crossInner
assert_no_sorry crossMinus
assert_no_sorry cutStep
assert_no_sorry finiteOutside

end MamenasVisser.ConformalFlight
