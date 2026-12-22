import Mathlib.Analysis.SpecialFunctions.BinaryEntropy
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Each index identifies an odd-total decision and its history just before
the two offers. Use distinct indices for repeated visits. The exposure
weights w need not sum to one. Given the index, p is the probability
the lower endpoint wins. Even totals have one load output and contribute
zero. H counts conditional load entropy in nats. It excludes the offers,
other records and entropy of the choice of preparation.

Q uses the squared residual about the fixed fair midpoint, divided by 12.
An odd split has residual ±1/2 for every p. Centering at the actual mean
instead gives p(1-p)/12. Only their values and slopes at fairness agree.
-/

namespace Thread.Causal
noncomputable section

variable {ι : Type*} (s : Finset ι) (w p : ι → ℝ → ℝ)

def total (F : ℝ → ℝ) (t : ℝ) := ∑ i ∈ s, w i t * F (p i t)

def H := total s w p Real.binEntropy
def Q (t : ℝ) := (∑ i ∈ s, w i t) / 48
def centered := total s w p (fun x => x*(1-x)/12)

theorem capacity (t : ℝ) :
    48 * Real.log 2 * Q s w t = ∑ i ∈ s, w i t * Real.log 2 := by
  rw [← Finset.sum_mul]
  unfold Q
  ring

/-- Includes deterministic offers. No normalization is needed. -/
theorem bound (t : ℝ) (hw : ∀ i ∈ s, 0 ≤ w i t) :
    H s w p t ≤ 48 * Real.log 2 * Q s w t := by
  rw [capacity]
  exact Finset.sum_le_sum fun i hi =>
    mul_le_mul_of_nonneg_left Real.binEntropy_le_log_two (hw i hi)

theorem saturation (t : ℝ) (hw : ∀ i ∈ s, 0 ≤ w i t) :
    H s w p t = 48 * Real.log 2 * Q s w t ↔
      ∀ i ∈ s, w i t = 0 ∨ p i t = 1/2 := by
  rw [capacity, H, total, Finset.sum_eq_sum_iff_of_le (fun i hi =>
    mul_le_mul_of_nonneg_left Real.binEntropy_le_log_two (hw i hi))]
  simp only [mul_eq_mul_left_iff, Real.binEntropy_eq_log_two, one_div]
  simp only [or_comm]

variable (hw : ∀ i ∈ s, DifferentiableAt ℝ (w i) 0)
  (hp : ∀ i ∈ s, DifferentiableAt ℝ (p i) 0)
  (fair : ∀ i ∈ s, p i 0 = 1/2)

include hw hp fair in
theorem stationary (F : ℝ → ℝ) (hF : HasDerivAt F 0 (1/2)) :
    deriv (total s w p F) 0 = F (1/2) * (48 * deriv (Q s w) 0) := by
  have q : HasDerivAt (Q s w) ((∑ i ∈ s, deriv (w i) 0) / 48) 0 :=
    (HasDerivAt.fun_sum (u := s) (A := w)
      (fun i hi => (hw i hi).hasDerivAt)).div_const 48
  have h : HasDerivAt (total s w p F)
      (∑ i ∈ s, deriv (w i) 0 * F (1/2)) 0 := by
    apply HasDerivAt.fun_sum (A := fun i t => w i t * F (p i t))
    intro i hi
    have hx : HasDerivAt F 0 (p i 0) := by rw [fair i hi]; exact hF
    simpa only [Function.comp_def, fair i hi, zero_mul, mul_zero, add_zero] using
      (hw i hi).hasDerivAt.mul (hx.comp 0 (hp i hi).hasDerivAt)
  rw [h.deriv, ← Finset.sum_mul, q.deriv]
  ring

include hw hp fair in
theorem firstLaw :
    deriv (H s w p) 0 = 48 * Real.log 2 * deriv (Q s w) 0 := by
  have h : HasDerivAt Real.binEntropy 0 (1/2) := by
    simpa only [show (1 : ℝ) - 1/2 = 1/2 by norm_num, sub_self] using
      Real.hasDerivAt_binEntropy (p := 1/2) (by norm_num) (by norm_num)
  rw [H, stationary s w p hw hp fair _ h, one_div, Real.binEntropy_two_inv]
  ring

include hw hp fair in
theorem centeredSlope :
    deriv (centered s w p) 0 = deriv (Q s w) 0 := by
  have x := hasDerivAt_id' (𝕜 := ℝ) (1/2)
  have h : HasDerivAt (fun z : ℝ => z*(1-z)/12) 0 (1/2) := by
    convert (x.mul (x.const_sub 1)).div_const 12 using 1
    norm_num
  rw [centered, stationary s w p hw hp fair _ h]
  ring

assert_no_sorry capacity
assert_no_sorry bound
assert_no_sorry saturation
assert_no_sorry stationary
assert_no_sorry firstLaw
assert_no_sorry centeredSlope

end
end Thread.Causal
