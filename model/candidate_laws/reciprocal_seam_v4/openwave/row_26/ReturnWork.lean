import Mathlib.Data.Real.Basic
import Mathlib.LinearAlgebra.BilinearMap
import Mathlib.Tactic.Abel
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! BC return protocol. Work is in units of χ. The single-booking law is
the conclusion of RailWork.Form.booked with electric calibration at BC.
The local registration, common launch and absence of any intervening
current are physical premises. No absolute field value is fixed here. -/

namespace ReciprocalSeam.ReturnWork

/-- The second write starts at e₁ + δ and ends at eFinal + δ before
the reverse booking. The intermediate reading e₁ drops out. -/
theorem work (e₀ e₁ eFinal δ w₁ w₂ : ℝ)
    (first : w₁ = δ * (e₀ + e₁ + δ))
    (second : w₂ = (-δ) * ((e₁ + δ) + (eFinal + δ) + (-δ))) :
    w₁ + w₂ = -δ * (eFinal - e₀) := by
  rw [first, second]
  ring

variable {E V : Type*} [AddCommGroup E] [Module ℝ E] [AddCommGroup V] [Module ℝ V]
    (K : E →ₗ[ℝ] V) (J : V →ₗ[ℝ] E) (bc x : E) (y : V) (δ : ℝ)

/-- x,y are the common fields after the first free write. The second
write starts with the booking δ at BC. The reverse booking follows it. -/
def magnetic : V := y - K (x + δ • bc)

def electric : E := x + δ • bc + J (magnetic K bc x y δ) + (-δ) • bc

theorem differences :
    magnetic K bc x y δ - magnetic K bc x y 0 = (-δ) • K bc ∧
    electric K J bc x y δ - electric K J bc x y 0 = J ((-δ) • K bc) := by
  have h : magnetic K bc x y δ - magnetic K bc x y 0 = (-δ) • K bc := by
    simp [magnetic, map_add, neg_smul]
  refine ⟨h, ?_⟩
  unfold electric
  rw [← h, map_sub]
  simp only [neg_smul, neg_zero, zero_smul]
  abel

/-- The coefficient is the signed BC reading of J K applied to its unit
vector. Under the adjoint identity in RailWork.Form.cross it is the
magnetic quadratic applied to K bc. -/
theorem shift (readBC : E →ₗ[ℝ] ℝ) :
    readBC (electric K J bc x y δ) - readBC (electric K J bc x y 0) =
      -δ * readBC (J (K bc)) := by
  rw [← map_sub, (differences K J bc x y δ).2]
  simp

/-- For this registration the two incident faces have areas 2 and 1,
with opposite signs and an incidence factor of 1/3 on each update. -/
theorem incident :
    ((1 : ℝ) / 3)^2 / 2 + ((-1 : ℝ) / 3)^2 / 1 = 1 / 6 := by ring

/-- The price of the difference field follows from free conservation
and the pure magnetic calibration on one ray, even for an unknown launch. -/
theorem difference_price (price : E → V → ℝ) (c : ℝ)
    (free : ∀ u v, price (u + J v) v = price u (v + K u))
    (pure : ∀ a : ℝ, price 0 (a • K bc) = a^2 * c) :
    price (electric K J bc x y δ - electric K J bc x y 0)
      (magnetic K bc x y δ - magnetic K bc x y 0) = δ^2 * c := by
  obtain ⟨hy, hx⟩ := differences K J bc x y δ
  rw [hx, hy]
  simpa only [map_zero, add_zero, zero_add, pure, neg_sq] using free 0 ((-δ) • K bc)

/-- With a matched unbooked copy, the corrected work is positive for
either nonzero direction of booking, even if total work alone is negative. -/
theorem corrected (e₀ eFinal eOff w δ : ℝ)
    (total : w = -δ * (eFinal - e₀))
    (change : eFinal - eOff = -δ * (1 / 6)) :
    w + δ * (eOff - e₀) = δ^2 / 6 := by
  linear_combination total - δ * change

assert_no_sorry work
assert_no_sorry differences
assert_no_sorry shift
assert_no_sorry incident
assert_no_sorry difference_price
assert_no_sorry corrected

end ReciprocalSeam.ReturnWork
