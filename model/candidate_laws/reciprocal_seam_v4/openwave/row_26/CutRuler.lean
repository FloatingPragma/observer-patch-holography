import Mathlib.Data.Real.Basic
import Mathlib.Order.Interval.Finset.Nat
import Mathlib.Analysis.Convex.Slope
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! The wide-pulse comparison on a common ordered ruler. Histogram bounds,
their uncertainties, and the two earlier equalities are inputs.
From Lean/ run lake env lean -DwarningAsError=true
  ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/CutRuler.lean -/

namespace ReciprocalSeam.CutRuler
noncomputable section

/-- Length from the origin to slot i. Cut j follows slot j. -/
def position (cuts : Finset ℕ) (w : ℕ → ℝ) (i : ℕ) : ℝ :=
  ∑ j ∈ cuts, if j < i then w j else 0

def mean (slots cuts : Finset ℕ) (w p : ℕ → ℝ) : ℝ :=
  ∑ i ∈ slots, p i * position cuts w i

def tail (slots : Finset ℕ) (p : ℕ → ℝ) (j : ℕ) : ℝ :=
  ∑ i ∈ slots, if j < i then p i else 0

def mass (cuts band : Finset ℕ) (w : ℕ → ℝ) : ℝ :=
  ∑ j ∈ cuts, if j ∈ band then w j else 0

theorem mean_tail (slots cuts : Finset ℕ) (w p : ℕ → ℝ) :
    mean slots cuts w p = ∑ j ∈ cuts, w j * tail slots p j := by
  unfold mean position tail
  simp_rw [Finset.mul_sum]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun i _ => ?_
  by_cases h : j < i <;> simp [h, mul_comm]

theorem displacement (slots cuts : Finset ℕ) (w live blank : ℕ → ℝ) :
    mean slots cuts w live - mean slots cuts w blank =
      ∑ j ∈ cuts, w j * (tail slots live j - tail slots blank j) := by
  simp_rw [mean_tail, mul_sub, Finset.sum_sub_distrib]

/-- Uniform errors apply to the reported tail contrasts themselves.
The same normalized, nonnegative lengths are used on both arms. -/
theorem margin (slots cuts band : Finset ℕ) (w live blank report : ℕ → ℝ)
    (hi lo ε : ℝ) (hw : ∀ j ∈ cuts, 0 ≤ w j) (hn : ∑ j ∈ cuts, w j = 1)
    (err : ∀ j ∈ cuts, |report j - (tail slots live j - tail slots blank j)| ≤ ε)
    (bound : ∀ j ∈ cuts, (if j ∈ band then hi else lo) ≤ report j) :
    mass cuts band w * (hi - lo) + lo - ε ≤
      mean slots cuts w live - mean slots cuts w blank := by
  rw [displacement]
  calc
    _ = ∑ j ∈ cuts, ((if j ∈ band then w j else 0) * (hi - lo) + w j * (lo - ε)) := by
      unfold mass
      rw [Finset.sum_add_distrib, ← Finset.sum_mul, ← Finset.sum_mul, hn, one_mul, add_sub_assoc]
    _ ≤ _ := by
      refine Finset.sum_le_sum fun j hj => ?_
      have h := (abs_le.mp (err j hj)).2
      have h' := bound j hj
      by_cases hb : j ∈ band
      · simp only [if_pos hb] at h' ⊢
        rw [← mul_add]
        apply mul_le_mul_of_nonneg_left _ (hw j hj)
        linarith
      · simp only [if_neg hb, zero_mul, zero_add] at h' ⊢
        apply mul_le_mul_of_nonneg_left _ (hw j hj)
        linarith

/-- Data thresholds for stop 44. Slots 0 through 199 and cuts 0 through 198. -/
theorem wide (w live blank report : ℕ → ℝ) (ε : ℝ)
    (hw : ∀ j ∈ Finset.range 199, 0 ≤ w j)
    (hn : ∑ j ∈ Finset.range 199, w j = 1)
    (hm : 0.01 ≤ mass (Finset.range 199) (Finset.Icc 64 80) w)
    (he : ε ≤ 0.000001)
    (err : ∀ j ∈ Finset.range 199,
      |report j - (tail (Finset.range 200) live j - tail (Finset.range 200) blank j)| ≤ ε)
    (bound : ∀ j ∈ Finset.range 199,
      (if j ∈ Finset.Icc 64 80 then (0.00013 : ℝ) else -0.000000000001) ≤ report j) :
    0 < mean (Finset.range 200) (Finset.range 199) w live -
      mean (Finset.range 200) (Finset.range 199) w blank := by
  refine lt_of_lt_of_le ?_ (margin _ _ _ w live blank report 0.00013 (-0.000000000001)
    ε hw hn err bound)
  linarith only [hm, he]

/-- No concave interpolation through these readings for any strictly
increasing appointments on a common clock. -/
theorem no_concave {s : Set ℝ} {f : ℝ → ℝ} {t₀ t₁ t₂ : ℝ}
    (h₀ : t₀ ∈ s) (h₂ : t₂ ∈ s) (h01 : t₀ < t₁) (h12 : t₁ < t₂)
    (a : f t₀ = 0) (b : f t₁ = 0) (c : 0 < f t₂) :
    ¬ ConcaveOn ℝ s f := by
  intro hf
  have h := hf.slope_anti_adjacent h₀ h₂ h01 h12
  rw [a, b, sub_zero, sub_zero, zero_div] at h
  exact (not_lt_of_ge h) (div_pos c (sub_pos.mpr h12))

assert_no_sorry mean_tail
assert_no_sorry displacement
assert_no_sorry margin
assert_no_sorry wide
assert_no_sorry no_concave

end
end ReciprocalSeam.CutRuler
