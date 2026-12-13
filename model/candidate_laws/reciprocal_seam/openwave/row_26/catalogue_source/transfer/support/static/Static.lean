import Mathlib.Algebra.Group.Hom.Basic
import Mathlib.Logic.Function.Iterate
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.StaticCut
set_option autoImplicit false

/-- The same booked displacement works over an arbitrary recurring background.
The reverse exchange cancels it even if the common field has evolved. -/
theorem retains {X : Type*} [AddCommGroup X] (F : X →+ X)
    (a b : X) (fixed : F b = b) (n : ℕ) :
    F^[n] (a+b) = F^[n] a + b ∧ F^[n] (a+b) - b = F^[n] a := by
  have h : F^[n] (a+b) = F^[n] a + b := by
    induction n with
    | zero => rfl
    | succ n ih =>
      rw [Function.iterate_succ_apply', ih, map_add, fixed, Function.iterate_succ_apply']
  exact ⟨h, by rw [h, add_sub_cancel_right]⟩

/-- With the field multiplier one on static currents, the background
pairing is the signed cut reading, the shear pairing is zero by closure. -/
theorem paid (price gain cut shear squares : ℝ) (closed : shear=0)
    (neutral : cut=0) (registered : price=gain*(2*cut+squares-shear/3)/36) :
    price=gain*squares/36 := by rw [registered, neutral, closed]; ring

assert_no_sorry retains
assert_no_sorry paid
end ReciprocalSeam.StaticCut
