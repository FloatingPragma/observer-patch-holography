import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace OPH.ReciprocalSeam.ExteriorBalance

/-- The ratio of static Schwarzschild lapse readings between two distinct
areal radii determines the mass length. This form has the denominators
cleared on the common static exterior. -/
theorem equal_lapse_ratio {a b m n : ℝ} (apart : a ≠ b)
    (ratio : (a-2*m)*(b-2*n) = (a-2*n)*(b-2*m)) : m = n := by
  have fac : (a-b)*(m-n) = 0 := by linear_combination ratio / 2
  exact sub_eq_zero.mp ((mul_eq_zero.mp fac).resolve_left (sub_ne_zero.mpr apart))

/-- Clock averaging carries the boundary or conservation defect. The
integrated virial balance is a physical hypothesis on the complete stress. -/
theorem clock_averaged_pressure {T p initial final defect e : ℝ} (duration : 0 < T)
    (balance : 2*T*p = final - initial + defect) (err : |defect| ≤ e) :
    |p| ≤ (|final-initial| + e)/(2*T) := by
  apply (le_div_iff₀ (by positivity : 0 < 2*T)).2
  calc
    |p| * (2*T) = |2*T*p| := by rw [abs_mul, abs_of_pos (by positivity : 0 < 2*T), mul_comm]
    _ = |final-initial+defect| := congrArg abs balance
    _ ≤ |final-initial| + |defect| := abs_add_le _ _
    _ ≤ |final-initial| + e := add_le_add (le_refl _) err

/-- A booked exchange adds the difference of the two locally read charges. -/
theorem exchange_flux {f g l r l' r' : ℚ} (fields : f = g)
    (left : l = l') (right : r = r') :
    f + (r-l) = g + (r'-l') := by simp [fields, left, right]

/-- Each booked reading factors through the retained charge/field records.
Induction transports that factorization to every finite sequence of commands. -/
theorem booked_records {A R C : Type} (read : A → R)
    (step : A → C → A) (receiptStep : R → C → R)
    (native : ∀ a c, read (step a c) = receiptStep (read a) c)
    (commands : List C) (a b : A) (paired : read a = read b) :
    read (commands.foldl step a) = read (commands.foldl step b) := by
  induction commands generalizing a b with
  | nil => exact paired
  | cons c cs ih =>
    apply ih
    simpa only [native] using congrArg (fun r => receiptStep r c) paired

assert_no_sorry exchange_flux
assert_no_sorry booked_records
assert_no_sorry equal_lapse_ratio
assert_no_sorry clock_averaged_pressure
end OPH.ReciprocalSeam.ExteriorBalance
