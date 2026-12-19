import ObserverPatchHolography.EinsteinBranch.Entropy
import Mathlib.Data.Fintype.Pi
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Util.AssertNoSorry

/-! A child meets the same load on the quiet branch and the other member of
a consecutive pair on the exposed branch. Stock refers to transactions and
comparison signs. Any equality with a physical area is a separate premise. -/
namespace Spindle.Stock

open OPH.EinsteinBranch

def lower (x y : ℕ) (winner : Bool) : ℕ :=
  (x + y) / 2 + if winner then (x + y) % 2 else 0

def tip (m : Fin 2) (big : Bool) : ℕ := m.val + if big then 1 else 0

/-- The child's low address sees the same output on both signs exactly
when the parent's outgoing load equals the tip. The other output follows
by conservation. Both input orders are covered. -/
theorem child :
    ∀ (m : Fin 2) (big b : Bool),
      lower (tip m big) (tip m big) b = tip m big ∧
      lower (tip m (!big)) (tip m big) b = tip m b ∧
      lower (tip m big) (tip m (!big)) b = tip m b := by decide

/-- In the transaction alphabet, none means the common quiet outcome.
On the other branch every child comparison can be read individually. -/
def transaction {α : Type} (word : Bool × α) : Option α :=
  if word.1 then none else some word.2

theorem quiet {α : Type} (x y : α) :
    transaction (true,x) = transaction (true,y) ∧
    transaction (true,x) ≠ transaction (false,y) := by simp [transaction]

theorem exposed {α : Type} (x y : α) :
    transaction (false,x) = transaction (false,y) ↔ x = y := by simp [transaction]

noncomputable section

/-- A fixed transaction constrains each odd sign separately. The other
signs can be any tuple. The reach and stopping argument is in INCIDENCE.md. -/
theorem multiplicity (fixed free : ℕ) (v : Fin fixed → Bool) :
    Fintype.card {z : (Fin fixed → Bool) × (Fin free → Bool) // z.1 = v}
      = 2 ^ free := by
  let e : {z : (Fin fixed → Bool) × (Fin free → Bool) // z.1 = v} ≃
      (Fin free → Bool) :=
    { toFun := fun x => x.val.2
      invFun := fun y => ⟨(v, y), rfl⟩
      left_inv := by rintro ⟨⟨a,b⟩,h⟩; change a = v at h; subst a; rfl
      right_inv := by intro; rfl }
  rw [Fintype.card_congr e]
  simp

/-- For a unit probability transfer from x to y at fixed total slots,
the Shannon slope depends only on the number of revealed signs. -/
theorem revealed (x y a b slots : ℕ) (hx : x + a = slots) (hy : y + b = slots)
    (Z : ℝ) (hz : 0 < Z) :
    Real.log (2 ^ a / Z) - Real.log (2 ^ b / Z) =
      ((y : ℝ) - x) * Real.log 2 := by
  have counts : (a : ℝ) - b = (y : ℝ) - x := by
    have h : a + x = y + b := by omega
    rw [sub_eq_sub_iff_add_eq_add]
    exact_mod_cast h
  rw [Real.log_div (by positivity) hz.ne', Real.log_div (by positivity) hz.ne',
    Real.log_pow, Real.log_pow, ← counts]
  ring

def reader (m : ℕ) (p : ℝ) : CentralSectorData Bool where
  probability := fun quiet => if quiet then p else 1-p
  blockEntropy := fun quiet => if quiet then 0 else Real.log m
  edgeDim := fun quiet => if quiet then m else 1

theorem outside (m : ℕ) (p : ℝ) :
    edgeEntropy (reader m p) = p * Real.log m := by simp [edgeEntropy, reader]

/-- Uniform child signs in the exposed sector. No hypothesized area enters. -/
theorem stock_slope (m : ℕ) {p : ℝ → ℝ} {d : ℝ} (hp : HasDerivAt p d 0)
    (fair : p 0 = 1/2) :
    HasDerivAt (fun t => bulkEntropy (reader m (p t))) (-d * Real.log m) 0 ∧
    HasDerivAt (fun t => edgeEntropy (reader m (p t))) (d * Real.log m) 0 := by
  constructor
  · have h := (hasDerivAt_const (0:ℝ) (1:ℝ)).sub hp
    have a : p 0 ≠ 0 := by rw [fair]; norm_num
    have b : (fun t => 1 - p t) 0 ≠ 0 := by simp only [fair]; norm_num
    have dh := ((hp.mul (hp.log a)).add (h.mul (h.log b))).neg
    convert dh.add (h.mul_const (Real.log m)) using 1
    · funext t
      simp [bulkEntropy, shannonTerm, reader]
    · simp only [Pi.sub_apply, fair]
      rw [show (1:ℝ)-1/2=1/2 by norm_num]
      ring
  · simp_rw [outside]
    exact hp.mul_const _

/-- Positive entropy magnitudes in the two disjoint strata. The proportionality
constant, possibly negative, drops out of the normalized contrast. -/
theorem common_price (p q a b c : ℝ) (hp : 0 < p) (hq : 0 < q)
    (ha : a = c*p) (hb : b = c*q) : a/p - b/q = 0 := by
  rw [ha, hb, mul_div_cancel_right₀ _ hp.ne', mul_div_cancel_right₀ _ hq.ne', sub_self]

/-- A coarse register must reassign the conditional entropy slope to openness. -/
theorem refine (coarse fine extra outsideC outsideF : ℝ)
    (chain : fine = coarse + extra) (h : fine + outsideF = 0) :
    coarse + outsideC = 0 ↔ outsideC = outsideF + extra := by
  constructor <;> intro <;> linarith

assert_no_sorry child
assert_no_sorry multiplicity
assert_no_sorry revealed
assert_no_sorry quiet
assert_no_sorry exposed
assert_no_sorry outside
assert_no_sorry stock_slope
assert_no_sorry common_price
assert_no_sorry refine
#print axioms stock_slope
#print axioms child

end
end Spindle.Stock
