import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace OPH.ReciprocalSeam.CentralRelease

/-- A change at a remote source enters a test charge's hop energy linearly,
even in a nonzero background field prepared independently for that tag. -/
theorem difference_of_prices (f e q : ℝ) :
    (((f+e+q)^2-(f+e)^2)/2) - (((f+q)^2-f^2)/2) = q*e := by ring

/-- Matched elapsed time cancels between the standing and phase launches.
The resulting signed observable is the detuning per unit of exchange. -/
theorem relative_detuning {δ J k : ℝ} (hJ : J ≠ 0) (hk : k ≠ 0) :
    -(δ*k)/(-J*k) = δ/J := by field_simp

/-- Opposite unequal charges isolate a common potential with positive passive
weights. Equal masses are unnecessary. The response is in the calibrated
exchange units of each observer's guide. -/
theorem common_gradient (mPos mNeg U E p n : ℝ)
    (hp : p=mPos*U+E) (hn : n=mNeg*U-3*E) :
    3*p+n=(3*mPos+mNeg)*U := by rw [hp,hn];ring

theorem all_electric {mPos mNeg U E p n : ℝ}
    (pos : 0<mPos) (neg : 0<mNeg)
    (hp : p=mPos*U+E) (hn : n=mNeg*U-3*E) (held : 3*p+n=0) :
    U=0 := by
  have H := (common_gradient mPos mNeg U E p n hp hn).symm.trans held
  have nz : 3*mPos+mNeg ≠ 0 := by positivity
  exact (mul_eq_zero.mp H).resolve_left nz

/-- Carry two independent measurement boxes through the charge cancellation. -/
theorem intercept_interval {a b c d p n : ℝ}
    (hp : a≤p ∧ p≤b) (hn : c≤n ∧ n≤d) :
    (3*a+c)/4 ≤ (3*p+n)/4 ∧ (3*p+n)/4 ≤ (3*b+d)/4 := by
  obtain ⟨ha,hb⟩ := hp
  obtain ⟨hc,hd⟩ := hn
  constructor <;> linarith

assert_no_sorry difference_of_prices
assert_no_sorry relative_detuning
assert_no_sorry common_gradient
assert_no_sorry all_electric
assert_no_sorry intercept_interval

end OPH.ReciprocalSeam.CentralRelease
