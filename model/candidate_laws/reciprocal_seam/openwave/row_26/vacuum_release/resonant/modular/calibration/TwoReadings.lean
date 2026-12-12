import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Two independent readings at the stationary rim. The area and stress
weights are unknown parameters here. No proper ruler is defined by the
entropy or by a release result. -/
namespace OPH.ReciprocalSeam.TwoReadings

/-- A comparison that changes only work determines the first coefficient.
The equal-work control is needed for the second coefficient. -/
theorem identify (b w k E Z : ℝ) (he : E ≠ 0) (hz : Z ≠ 0) :
    (w*E + k*0 = b*E ∧ w*0 + k*Z = b*0) ↔ (w=b ∧ k=0) := by
  constructor
  · rintro ⟨a,c⟩
    simp only [mul_zero, add_zero, zero_add] at a c
    exact ⟨mul_right_cancel₀ he a, (mul_eq_zero.mp c).resolve_right hz⟩
  · rintro ⟨rfl,rfl⟩
    simp

/-- A linear response is checked on the two measured directions.
Here b is the modular coefficient, w,k are the normalized bulk weights,
and u,v are the signed boundary cost weights, including eta. -/
theorem two_tests (b w k u v E Z : ℝ) (he : E ≠ 0) (hz : Z ≠ 0) :
    ((w*E + k*0 = b*E ∧ w*0 + k*Z = b*0) ∧
     (u*E + v*0 = -b*E ∧ u*0 + v*Z = -b*0)) ↔
    (∀ x y : ℝ, w*x+k*y = b*x ∧ b*x+(u*x+v*y)=0) := by
  constructor
  · rintro ⟨bulk,area⟩
    obtain ⟨rfl,rfl⟩ := (identify b w k E Z he hz).mp bulk
    obtain ⟨hu,hv⟩ := (identify (-w) u v E Z he hz).mp area
    intro x y
    rw [hu,hv]
    constructor <;> ring
  · intro h
    have e := h E 0
    have z := h 0 Z
    exact ⟨⟨e.1,z.1⟩, ⟨by linarith [e.2], by linarith [z.2]⟩⟩

/-- When b*x is the entropy derivative, A is the fixed-volume area
derivative and Q is the normalized physical stress integral, this gives
the exact mismatch of the two sides of the rest-frame equation, before
division by the independently calibrated geometric factor. -/
theorem residual (b x Q eta A C G : ℝ) (shape : A = -C*G) :
    eta*C*G-Q = (b*x-Q) - (b*x+eta*A) := by rw [shape]; ring

/-- Matching the sum of the two errors is insufficient to identify
either of the two physical premises. -/
theorem cancellation (s d : ℝ) (hd : d ≠ 0) :
    s-(s+d) = s+(-s-d) ∧ s-(s+d) ≠ 0 := by
  constructor
  · ring
  · intro h
    exact hd (by linarith)

assert_no_sorry identify
assert_no_sorry two_tests
assert_no_sorry residual
assert_no_sorry cancellation
end OPH.ReciprocalSeam.TwoReadings
