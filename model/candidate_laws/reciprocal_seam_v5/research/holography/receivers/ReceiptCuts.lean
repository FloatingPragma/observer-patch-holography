import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Receiver counts in a common comparison panel. A cut reports whether
two names are on opposite sides. The measured distances are inputs. -/
namespace ReciprocalSeamV5.ReceiptCuts
open Finset

def bit (a b : Bool) : ℝ := if a = b then 0 else 1

/-- Two neighbours A and E, the centre C, a far receiver B, and a new origin X. -/
def good (ca ce cb cx ae ab ax eb ex bx : ℝ) : Prop :=
  cb + cx + bx + ae ≤ ca + ce + ab + ax + eb + ex

theorem oneCut (a e b c x : Bool) :
    good (bit c a) (bit c e) (bit c b) (bit c x) (bit a e)
      (bit a b) (bit a x) (bit e b) (bit e x) (bit b x) := by
  cases a <;> cases e <;> cases b <;> cases c <;> cases x <;>
    simp [good, bit] <;> linarith

variable {ι : Type} [Fintype ι]

def dist (w : ι → ℝ) (a b : ι → Bool) := ∑ i, w i * bit (a i) (b i)

/-- All nonnegatively weighted sums of cuts satisfy the same comparison. -/
theorem panel (w : ι → ℝ) (hw : ∀ i, 0 ≤ w i) (a e b c x : ι → Bool) :
    good (dist w c a) (dist w c e) (dist w c b) (dist w c x) (dist w a e)
      (dist w a b) (dist w a x) (dist w e b) (dist w e x) (dist w b x) := by
  unfold good dist
  simp only [← sum_add_distrib]
  apply sum_le_sum
  intro i _
  simp only [← mul_add]
  exact mul_le_mul_of_nonneg_left (oneCut (a i) (e i) (b i) (c i) (x i)) (hw i)

/-- Five-name obstruction. Even ten separately perturbed readings would need
maximum error at least 1/5 of a first-receipt count. -/
theorem cost (ca ce cb cx ae ab ax eb ex bx ε : ℝ)
    (g : good ca ce cb cx ae ab ax eb ex bx)
    (hca : ca ≤ 1 + ε) (hce : ce ≤ 1 + ε)
    (hcb : 3727 - ε ≤ cb) (hcx : 5475 - ε ≤ cx) (hae : 2 - ε ≤ ae)
    (hab : ab ≤ 3726 + ε) (hax : ax ≤ 5474 + ε)
    (heb : eb ≤ 3726 + ε) (hex : ex ≤ 5474 + ε)
    (hbx : 9200 - ε ≤ bx) : 1 / 5 ≤ ε := by
  unfold good at g
  linarith

/-- This is the archived witness with origin 1444937728 and anchors C,A0,A2,B−. -/
theorem initialReports :
    ¬good 1 1 3727 5475 2 3726 5474 3726 5474 9200 := by
  unfold good
  linarith

/-- For a nonnegative coordinate the earlier-supplier score is its capped value. -/
theorem earlier (r x : ℝ) :
    (r + 1 - (r - x + |x - 1|)) / 2 = min x 1 := by
  rcases le_total x 1 with h|h
  · rw [min_eq_left h, abs_of_nonpos (sub_nonpos.mpr h)]
    ring
  · rw [min_eq_right h, abs_of_nonneg (sub_nonneg.mpr h)]
    ring

/-- Three leading slots with no extra convention on how to share a surplus. -/
theorem extend (p t : ℝ) (lo : 0 ≤ p) (hi : p ≤ 1) (pos : 0 ≤ t)
    (use : p < 1 → t = 0) : 0 ≤ p+t ∧ min (p+t) 1 = p := by
  refine ⟨add_nonneg lo pos, ?_⟩
  rcases hi.eq_or_lt with h|h
  · rw [h, min_eq_right (by linarith : 1 ≤ 1 + t)]
  · rw [use h, add_zero, min_eq_left hi]

assert_no_sorry panel
assert_no_sorry cost
assert_no_sorry initialReports
assert_no_sorry earlier
assert_no_sorry extend
end ReciprocalSeamV5.ReceiptCuts
