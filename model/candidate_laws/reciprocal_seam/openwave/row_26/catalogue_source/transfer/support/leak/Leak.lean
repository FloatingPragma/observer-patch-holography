import Mathlib.Algebra.Group.Hom.Basic
import Mathlib.Logic.Function.Iterate
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.Aperture
set_option autoImplicit false

/-- For a signed second moment B the stationary congruence gives
F (B x) = B (Y x) with Y the inverse transpose. Apply the calibrated
zero-charge test to first differences in that range. -/
theorem static_range {X : Type*} [AddCommGroup X] (F : X →+ X)
    (B Y : X → X) (inside neutral : X → Prop)
    (hstationary : ∀ x, F (B x) = B (Y x))
    (hcompact : ∀ x, inside (B x))
    (hsub : ∀ x y, inside x → inside y → inside (x-y))
    (hcharge : ∀ x, neutral (F x - x))
    (hread : ∀ x, neutral x → (∀ j : ℕ, j ≤ 8 → inside (F^[j] x)) → x = 0)
    (x : X) : F (B x) = B x := by
  apply sub_eq_zero.mp
  apply hread _ (hcharge _)
  intro j hj
  clear hj
  have h : F^[j] (F (B x) - B x) = B (Y^[j] (Y x)) - B (Y^[j] x) := by
    induction j with
    | zero => simp [hstationary]
    | succ n ih =>
      rw [Function.iterate_succ_apply', ih, map_sub, hstationary, hstationary,
        Function.iterate_succ_apply', Function.iterate_succ_apply']
  rw [h]
  exact hsub _ _ (hcompact _) (hcompact _)

assert_no_sorry static_range
end ReciprocalSeam.Aperture
