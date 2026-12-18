import Mathlib.Analysis.Calculus.InverseFunctionTheorem.FDeriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Local recovery from a square selection of detector means. The application
to Loom has separate analytic and interval checks of the derivative. -/
namespace Loom.LocalRate
open Filter
open scoped Topology

variable {X Y : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X]
  [CompleteSpace X] [NormedAddCommGroup Y] [NormedSpace ℝ Y]

/-- An invertible selected derivative supplies both a local decoder and a
way to vary one selected reading with the others held fixed. -/
theorem decoder {f : X → Y} {a : X} (D : X ≃L[ℝ] Y)
    (hf : HasStrictFDerivAt f (D : X →L[ℝ] Y) a) :
    ∃ read : Y → X, (∀ᶠ x in 𝓝 a, read (f x) = x) ∧
      (∀ᶠ y in 𝓝 (f a), f (read y) = y) ∧ Tendsto read (𝓝 (f a)) (𝓝 a) :=
  ⟨hf.localInverse f D a, hf.eventually_left_inverse,
    hf.eventually_right_inverse, hf.localInverse_tendsto⟩

/-- The three local seam readings determine the inverse kinetic weight
at any corner without using a global condition on the other corners. -/
theorem triangle (r s t : ℝ) :
    (r+s)/2+(r+t)/2-(s+t)/2 = r := by ring

theorem factorization {h m h' m' : ℝ}
    (a : 0 < h) (b : 0 < h') (c : 0 < m) (d : 0 < m')
    (kick : h*m = h'*m') (drift : h/m = h'/m') :
    h=h' ∧ m=m' := by
  have p : h^2 = h'^2 := by
    calc
      _ = (h*m)*(h/m) := by field_simp
      _ = (h'*m')*(h'/m') := by rw [kick, drift]
      _ = _ := by field_simp
  have e : h=h' := by nlinarith
  exact ⟨e, mul_left_cancel₀ a.ne' (by rw [kick, e])⟩

/-- Projected phase increments cancel on a closed oriented screen. -/
theorem closed {E F : Type*} [Fintype E] [Fintype F]
    (C : E → F → ℝ) (s : F → ℝ) (x : E → ℝ)
    (cancel : ∀ e, ∑ f, s f * C e f = 0) :
    ∑ f, s f * (∑ e, C e f * x e) = 0 := by
  simp_rw [Finset.mul_sum, ← mul_assoc]
  rw [Finset.sum_comm]
  apply Finset.sum_eq_zero
  intro e _
  rw [← Finset.sum_mul, cancel, zero_mul]

/-- Equal imaginary component and locally fixed phase fix the missing
real component away from a real doublet trace. -/
theorem missing {x y x' : ℝ} (hy : y ≠ 0) (phase : x*y-y*x'=0) : x=x' := by
  exact mul_left_cancel₀ hy (by linarith)

/-- First variations for log period and log gauge normalization.
A change in normalization cannot cancel the period in both readings. -/
theorem clock (h m b r : ℝ) (kick : b=h+m) (drift : r=h-m) :
    h=(b+r)/2 ∧ m=(b-r)/2 := by constructor <;> linarith

/-- Isotropic optical rate in a fixed chart interval. Equal rates only fix
the ratio between time and spatial calibration. -/
theorem optical {N B N' B' : ℝ} (hb : B ≠ 0) (hb' : B' ≠ 0) :
    N/B=N'/B' ↔ N*B'=N'*B := div_eq_div_iff hb hb'

/-- By issue t+D every comparison through label t is available if D
bounds the delay to the first copy. A seam attaining D brings its
next opening at the following receiver version. -/
theorem forecast {ι : Type*} (d : ι → ℕ) (e : ι) (t D : ℕ)
    (covers : ∀ j, d j ≤ D) (far : d e = D) :
    (∀ j, ∀ k ≤ t, k + d j ≤ t + D) ∧ t+1+d e = (t+D)+1 := by
  constructor
  · exact fun j k hk => Nat.add_le_add hk (covers j)
  · rw [far]
    omega

assert_no_sorry forecast
assert_no_sorry decoder
assert_no_sorry triangle
assert_no_sorry factorization
assert_no_sorry closed
assert_no_sorry missing
assert_no_sorry clock
assert_no_sorry optical
end Loom.LocalRate
