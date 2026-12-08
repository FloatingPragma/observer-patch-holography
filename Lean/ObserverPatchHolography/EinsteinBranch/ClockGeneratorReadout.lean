import ObserverPatchHolography.EinsteinBranch.ReferenceClockInvariant
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds

set_option autoImplicit false

/-!
# Reading a clock's generator from two changes of probability

Two receiver cohorts read the effects `E` and `P` before and after the
same operation. For the declared family `E + λ P`, the rise `B` in the
first probability and the drop `D` in the second obey `B = λ D`. The
coefficient of the generator is identifiable on every resolved opening,
regardless of the time spent there. The result uses the declared unit
coefficient of `E`; it identifies a relative coefficient within this
family. A common rescaling of the generator and an elapsed proper time
cannot be inferred from this quotient.
-/

namespace OPH.EinsteinBranch.ReferenceClock

open Matrix

/-- Real probability changes from the conserved generator. The hypotheses
allow every unitary that commutes with the declared generator. -/
theorem two_query_changes {n : Type*} [Fintype n] [DecidableEq n]
    (U ρ E P : Matrix n n ℂ) (c : ℝ) (hU : Uᴴ * U = 1)
    (hc : U * (E + (c : ℂ) • P) = (E + (c : ℂ) • P) * U) :
    (trace (U * ρ * Uᴴ * E)).re - (trace (ρ * E)).re =
      c * ((trace (ρ * P)).re - (trace (U * ρ * Uᴴ * P)).re) := by
  have h := congrArg Complex.re (changed_generator_witness U ρ E P (c : ℂ) hU hc)
  simp [Complex.sub_re, Complex.mul_re] at h
  linarith

/-- Every candidate coefficient consistent with a nonzero drop has the
same value. This formula uses only the two probability changes. -/
theorem identify_generator (B D c : ℝ) (reading : B = c * D) (resolved : D ≠ 0) :
    c = B / D :=
  (eq_div_iff resolved).2 reading.symm

/-- Two different coefficients predict the same phase rise at the same
flux drop precisely when that flux drop is zero. -/
theorem indistinguishable_iff_zero_drop (c₁ c₂ D : ℝ) (different : c₁ ≠ c₂) :
    c₁ * D = c₂ * D ↔ D = 0 := by
  constructor
  · intro h
    have hprod : (c₁ - c₂) * D = 0 := by rw [sub_mul, h, sub_self]
    exact (mul_eq_zero.mp hprod).resolve_left (sub_ne_zero.mpr different)
  · rintro rfl
    simp

/-- A positive observed flux drop larger than its allowance gives a
finite error bound using only the two estimates and their error budgets. -/
theorem generator_error_bound (B D b d c eB eD : ℝ)
    (reading : B = c * D) (hB : |B - b| ≤ eB) (hD : |D - d| ≤ eD)
    (resolved : eD < d) :
    |c - b / d| ≤ (eB + |b / d| * eD) / (d - eD) := by
  have hd : 0 < d := lt_of_le_of_lt (le_trans (abs_nonneg _) hD) resolved
  have hlo : d - eD ≤ D := by linarith [(abs_le.mp hD).1]
  have hDpos : 0 < D := lt_of_lt_of_le (sub_pos.mpr resolved) hlo
  have hb : b / d * d = b := div_mul_cancel₀ _ (ne_of_gt hd)
  have hid : (c - b / d) * D = (B - b) + (b / d) * (d - D) := by
    rw [reading]
    linear_combination -hb
  apply (le_div_iff₀ (sub_pos.mpr resolved)).2
  calc
    |c - b / d| * (d - eD) ≤ |c - b / d| * D :=
      mul_le_mul_of_nonneg_left hlo (abs_nonneg _)
    _ = |(c - b / d) * D| := by rw [abs_mul, abs_of_pos hDpos]
    _ ≤ |B - b| + |b / d| * |D - d| := by
      rw [hid, abs_sub_comm D d, ← abs_mul]
      exact abs_add_le _ _
    _ ≤ eB + |b / d| * eD := add_le_add hB (mul_le_mul_of_nonneg_left hD (abs_nonneg _))

/-- For the two-word clock with flux drop `sin²(ωt/2)/ω²`, every positive
exposure with `ωt ≤ π` is informative, with a uniform lower margin.
The exposure here belongs to the controller. -/
theorem short_exposure_contrast (ω t : ℝ) (hω : 0 < ω) (ht : 0 ≤ t)
    (hphase : ω * t ≤ Real.pi) :
    (t / Real.pi) ^ 2 ≤ Real.sin (ω * t / 2) ^ 2 / ω ^ 2 := by
  have hs := Real.mul_le_sin (x := ω * t / 2)
    (by positivity) (by linarith)
  have hbound : ω * (t / Real.pi) ≤ Real.sin (ω * t / 2) := by
    convert hs using 1
    ring
  have hsquare := pow_le_pow_left₀ (by positivity : 0 ≤ ω * (t / Real.pi)) hbound 2
  apply (le_div_iff₀ (sq_pos_of_pos hω)).2
  nlinarith only [hsquare]

assert_no_sorry two_query_changes
assert_no_sorry identify_generator
assert_no_sorry indistinguishable_iff_zero_drop
assert_no_sorry generator_error_bound
assert_no_sorry short_exposure_contrast

#print axioms two_query_changes
#print axioms identify_generator
#print axioms indistinguishable_iff_zero_drop
#print axioms generator_error_bound
#print axioms short_exposure_contrast

end OPH.EinsteinBranch.ReferenceClock
