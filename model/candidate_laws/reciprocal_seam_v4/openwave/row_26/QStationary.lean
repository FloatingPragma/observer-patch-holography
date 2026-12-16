import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! The three fixed-volume directions are hypotheses. At equal word weights,
drop the constant in the trit surprisal and divide by the area coefficient η.
The two outer letters then contribute L = log 2 / η on each receiver. -/

namespace ReciprocalSeam.QStationary

/-- Pair a score in order AD, AC, BD, BC with the two within-group
differences and the difference of the two group averages. -/
def Stationary (ad ac bd bc : ℝ) : Prop :=
  ad - bc = 0 ∧ ac - bd = 0 ∧ (ac + bd - ad - bc) / 2 = 0

variable {L aAD aAC aBD aBC bAD bAC bBD bBC : ℝ}

theorem levels
    (q : Stationary aAD (aAC + L) (aBD + L) aBC)
    (b : Stationary (bAD + L) bAC bBD (bBC + L)) :
    (aAD = aBC ∧ aAD = aAC + L ∧ aAD = aBD + L) ∧
    (bAC = bBD ∧ bAC = bAD + L ∧ bAC = bBC + L) := by
  obtain ⟨q₁, q₂, q₃⟩ := q
  obtain ⟨b₁, b₂, b₃⟩ := b
  constructor
  · exact ⟨by linarith only [q₁], by linarith only [q₁, q₂, q₃],
      by linarith only [q₁, q₂, q₃]⟩
  · exact ⟨by linarith only [b₂], by linarith only [b₁, b₂, b₃],
      by linarith only [b₁, b₂, b₃]⟩

theorem crossGap
    (q : Stationary aAD (aAC + L) (aBD + L) aBC)
    (b : Stationary (bAD + L) bAC bBD (bBC + L)) :
    aAD * bAC - aAC * bAD = L * (aAC + bAC) := by
  obtain ⟨⟨_, ha, _⟩, ⟨_, hb, _⟩⟩ := levels q b
  rw [ha, hb]
  ring

/-- Positivity at the smaller area on each side suffices. -/
theorem ratioOrder
    (q : Stationary aAD (aAC + L) (aBD + L) aBC)
    (b : Stationary (bAD + L) bAC bBD (bBC + L))
    (hL : 0 < L) (ha : 0 < aAC) (hb : 0 < bAD) :
    aAC / bAC < aAD / bAD := by
  have hc : 0 < bAC := by rw [(levels q b).2.2.1]; exact add_pos hb hL
  apply (div_lt_div_iff₀ hc hb).mpr
  apply sub_pos.mp
  rw [crossGap q b]
  exact mul_pos hL (add_pos ha hc)

assert_no_sorry levels
assert_no_sorry crossGap
assert_no_sorry ratioOrder

end ReciprocalSeam.QStationary
