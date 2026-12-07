import Mathlib

/-! A directly recorded stationary parity followed by a sharp vacancy location. -/
namespace OPH.ReciprocalSeam.DimerClockOrder

/-- Equal populations after an arbitrary transformation preserving the parity sector.
This includes arbitrary exposure or local retiming of the intact exchange Hamiltonian. -/
theorem parity_preserving_null (a b : ℂ) (p : ℝ) (h : p = 1 ∨ p = -1) :
    ‖a + (p : ℂ)*b‖ = ‖b + (p : ℂ)*a‖ := by
  rcases h with rfl | rfl
  · simp [add_comm]
  · simp only [Complex.ofReal_neg, Complex.ofReal_one, neg_one_mul]
    rw [show b + -a = -(a + -b) by ring, norm_neg]

/-- Reflection of the (X,Z) coordinates about the normalized Hamiltonian axis (-1,d).
This is one Bloch half-turn with exchange gain one. -/
def half (d : ℚ) (v : ℚ × ℚ) : ℚ × ℚ :=
  (((1-d^2)*v.1-2*d*v.2)/(1+d^2),(-2*d*v.1+(d^2-1)*v.2)/(1+d^2))

/-- With an even initial parity, reversing the two detunings reverses the sharp
location contrast. Odd parity reverses both outcomes. -/
theorem order_signal :
    half 8 (half (-8) (1,0)) = (3713/4225,2016/4225) ∧
    half (-8) (half 8 (1,0)) = (3713/4225,-2016/4225) ∧
    half 8 (half (-8) (-1,0)) = (-3713/4225,-2016/4225) ∧
    half (-8) (half 8 (-1,0)) = (-3713/4225,2016/4225) := by
  norm_num [half]

assert_no_sorry parity_preserving_null
assert_no_sorry order_signal
end OPH.ReciprocalSeam.DimerClockOrder
