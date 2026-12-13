import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace ReciprocalSeam.RepairGeometry

/-- In a three-vertex path the excluded partner cannot be its middle. -/
theorem partner (a b d : Fin 3) (ab : a ≠ b) (ad : a ≠ d)
    (edge : (b.val + 1 = d.val) ∨ (d.val + 1 = b.val)) :
    a = 0 ∨ a = 2 := by omega

/-- A comparison unchanged by each matched step stays unchanged for every wait. -/
theorem persist {A : Type} (record : A → ℝ) (v : ℕ → A)
    (step : ∀ i, record (v (i+1)) = record (v i)) (n : ℕ) :
    record (v n) = record (v 0) := by
  induction n with
  | zero => rfl
  | succ k ih => exact (step k).trans ih

/-- Invert an affine charge reading. Errors on each frequency are bounded by e. -/
theorem readout (a b p q e : ℝ) (lo : 0 ≤ p) (hi : p ≤ 1)
    (r s t : ℝ) (calA : |r-a| ≤ e) (calB : |s-b| ≤ e)
    (seen : |t-((1-p)*a+p*b)| ≤ e)
    (decode : (s-r)*q=t-r) : |(s-r)*(q-p)| ≤ 2*e := by
  rw [abs_le] at calA calB seen ⊢
  have h : 0 ≤ 1-p := by linarith
  constructor
  · nlinarith [mul_le_mul_of_nonneg_left calA.2 h, mul_le_mul_of_nonneg_left calB.2 lo]
  · nlinarith [mul_le_mul_of_nonneg_left calA.1 h, mul_le_mul_of_nonneg_left calB.1 lo]

/-- The measured total odd weight lower bounds the six-colour singlet fraction. -/
theorem singlet (s p : ℝ) (spectral : 30*p ≤ 18*s+15*(1-s)) :
    10*p-5 ≤ s := by linarith

/-- Independent determinant triples, with unknown matching. -/
theorem fragmented (weight overlap cross : ℝ) (pos : 0 ≤ weight)
    (frame : overlap = weight + (1-weight)/9)
    (comparison : 3*cross = 2-overlap) : cross ≤ 17/27 := by linarith

/-- A pair of readings with the same true mean can differ by at most two errors. -/
theorem nullTest (x y r e : ℝ) (u : |x-r| ≤ e) (v : |y-r| ≤ e) :
    |x-y| ≤ 2*e := by
  rw [abs_le] at u v ⊢
  constructor <;> linarith

end ReciprocalSeam.RepairGeometry
