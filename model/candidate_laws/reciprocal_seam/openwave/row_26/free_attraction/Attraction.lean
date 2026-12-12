import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

/-!
Finite comparisons of the two-bay echo and of the three-orientation trace.
The modal input is a translation-invariant continuation of the local face
stencil. No clause identifies visibility with force, or axes with proper radii.
-/

namespace OPH.ReciprocalSeam.FreeAttraction

open Finset

/-- In the field-traced echo, the term proportional to the cross loss
drops out of the local record for either fixed value of the other word.
This holds before weighting or summing either word's outcomes. -/
theorem local_visibility (gA gB gAB a a' b : ℝ) :
    Real.exp (-((a-a')^2 * gA + (b-b)^2 * gB + 2*(a-a')*(b-b)*gAB)) =
      Real.exp (-((a-a')^2 * gA)) := by
  simp

/-- Joint even/odd word coherences give the cross loss directly. -/
theorem cross_visibility (gA gB gAB : ℝ) :
    Real.log (Real.exp (-(gA + gB - 2*gAB)) / Real.exp (-(gA + gB + 2*gAB))) / 4 =
      gAB := by
  rw [← Real.exp_sub, Real.log_exp]
  ring

/-- Each orientation contributes one transverse fraction to the loss
and its complement to the secular electric work. -/
theorem mode_trace {x y z w : ℝ} (stencil : x + y + z = w) (mode : w ≠ 0) :
    x / w + y / w + z / w = 1 ∧
    (1 - x / w) + (1 - y / w) + (1 - z / w) = 2 := by
  have total : x / w + y / w + z / w = 1 := by
    rw [← add_div, ← add_div, stencil, div_self mode]
  exact ⟨total, by linarith⟩

/-- For an arbitrary finite list of nonzero modes, use the weights
of the Fourier difference between two nonzero separations. The weights
of a constant sum to zero. No equality involving the vacuum weights
is assumed. -/
theorem trace_difference {ι : Type*} (modes : Finset ι)
    (x y z w weight vacuum : ι → ℝ)
    (stencil : ∀ i ∈ modes, x i + y i + z i = w i)
    (mode : ∀ i ∈ modes, w i ≠ 0)
    (zero_total : ∑ i ∈ modes, weight i = 0) :
    (∑ i ∈ modes, weight i *
      ((1-x i/w i) + (1-y i/w i) + (1-z i/w i))) = 0 ∧
    (∑ i ∈ modes, weight i * vacuum i *
      (x i/w i + y i/w i + z i/w i)) =
      ∑ i ∈ modes, weight i * vacuum i := by
  constructor
  · calc
      _ = ∑ i ∈ modes, weight i * 2 := by
        refine sum_congr rfl ?_
        intro i hi
        rw [(mode_trace (stencil i hi) (mode i hi)).2]
      _ = 0 := by rw [← sum_mul, zero_total, zero_mul]
  · refine sum_congr rfl ?_
    intro i hi
    rw [(mode_trace (stencil i hi) (mode i hi)).1, mul_one]

/-- A released transverse mode has a bounded integrated signal at
every finite clock mark. This controls its contribution to the phase
rate independently of the visibility computation. -/
noncomputable def energy (w q p : ℝ) : ℝ := p^2 + w*q^2 - w*q*p/3

theorem integrated_mode {w : ℝ} (band : 0 < w ∧ w ≤ 9)
    (q p : ℕ → ℝ) (initial : p 0 = 0)
    (momentum : ∀ i, p (i+1) = p i - w*q i/3)
    (position : ∀ i, q (i+1) = q i + p (i+1)/3)
    (n : ℕ) :
    (w * ∑ i ∈ range n, q i)^2 ≤ 12 * energy w (q 0) (p 0) := by
  have fixed : ∀ j, energy w (q j) (p j) = energy w (q 0) (p 0) := by
    intro j
    induction j with
    | zero => rfl
    | succ j ih =>
      rw [← ih, position j, momentum j]
      unfold energy
      ring
  have telescope : ∀ j, w * ∑ i ∈ range j, q i = -3 * p j := by
    intro j
    induction j with
    | zero => simp [initial]
    | succ j ih =>
      rw [sum_range_succ, mul_add, ih, momentum j]
      ring
  rw [telescope n, ← fixed n]
  unfold energy
  nlinarith [mul_nonneg (le_of_lt band.1) (sq_nonneg (6 * q n - p n)),
    mul_nonneg (sub_nonneg.mpr band.2) (sq_nonneg (p n))]

/-- The source and receiver words each displace one seam. Reversing
just one preparation changes the measured work without changing its
blank-referenced self energy. -/
theorem reversal (kick receiver : ℝ) :
    (-kick)^2 = kick^2 ∧ (-kick)*receiver = -(kick*receiver) := by
  constructor <;> ring

/-- The two-vacancy translation eigenproblem reduces to a relative-coordinate
recurrence. If c = cos(K/2), the first line is its contact equation,
the second covers all separated sites d = j+2. -/
theorem dimer_solution (c : ℝ) (j : ℕ) :
    17 - c * (c/17) = 17 - c^2/17 ∧
    34 * (c/17)^(j+1) - c*((c/17)^j + (c/17)^(j+2)) =
      (17 - c^2/17) * (c/17)^(j+1) := by
  constructor
  · ring
  · rw [pow_succ, pow_succ, pow_succ]
    ring

/-- The measured kinetic curvatures on the homogeneous continued
guide are in the ratio 1 to 1/34. The same linear chemical reference
per vacancy cancels when comparing the bound pair with two singles. -/
theorem no_common_rest_calibration (unit offset : ℝ) (pos : 0 < unit)
    (single : 16 + offset = unit * 1)
    (pair : 288/17 + 2 * offset = unit * 34) : False := by
  linarith

/-- For a fixed incident flux, the charged dressing leaves the
electric term scalar on all words with equal charges on both sides. -/
theorem neutral_dressing (flux charge : ℝ) :
    (flux + (charge-charge))^2 - flux^2 = 0 := by ring

assert_no_sorry dimer_solution
assert_no_sorry no_common_rest_calibration
assert_no_sorry neutral_dressing
assert_no_sorry local_visibility
assert_no_sorry cross_visibility
assert_no_sorry mode_trace
assert_no_sorry trace_difference
assert_no_sorry integrated_mode
assert_no_sorry reversal

end OPH.ReciprocalSeam.FreeAttraction
