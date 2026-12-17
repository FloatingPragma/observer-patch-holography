import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A sharp order on a closed pair evolves by its two-order release.
    The reduction and the numerical calibration of the rotation are separate
    premises. Times here count further visits on the two local records. -/

namespace ReciprocalSeamV5.PairWindow
noncomputable section

def phase (w : ℝ) (n : ℕ) := Real.cos (n * w)
def hit (a w : ℝ) (n : ℕ) := a * (1 - phase w n) / 2

theorem recurrence (w : ℝ) (n : ℕ) :
    phase w (n+2) = 2 * Real.cos w * phase w (n+1) - phase w n := by
  unfold phase
  push_cast
  rw [show ((n:ℝ)+2)*w = ((n:ℝ)+1)*w + w by ring,
      show (n:ℝ)*w = ((n:ℝ)+1)*w - w by ring, Real.cos_add, Real.cos_sub]
  ring

theorem invariant (w : ℝ) (n : ℕ) :
    phase w n ^ 2 + phase w (n+1) ^ 2 -
      2 * Real.cos w * phase w n * phase w (n+1) = 1 - Real.cos w ^ 2 := by
  induction n with
  | zero => simp [phase]; ring
  | succ n ih =>
    rw [show n.succ + 1 = n + 2 by rfl, recurrence]
    linear_combination ih

/-- Two consecutive normalized contrasts cannot both be small. -/
theorem large (w : ℝ) (hc : |Real.cos w| ≤ 1/125) (n : ℕ) :
    7/10 ≤ |phase w n| ∨ 7/10 ≤ |phase w (n+1)| := by
  have sq (x : ℝ) (h : |x| < 7/10) : x^2 < 49/100 := by
    obtain ⟨l,r⟩ := abs_lt.mp h
    nlinarith
  by_contra! small
  obtain ⟨l,r⟩ := abs_le.mp hc
  have hp := mul_nonneg (sub_nonneg.mpr l) (sq_nonneg (phase w n + phase w (n+1)))
  have hm := mul_nonneg (sub_nonneg.mpr r) (sq_nonneg (phase w n - phase w (n+1)))
  have range := mul_nonneg (sub_nonneg.mpr l) (sub_nonneg.mpr r)
  nlinarith only [hp,hm,range,invariant w n,sq _ small.1,sq _ small.2]

theorem isolated (a x y : ℝ) (ha : 99/100 ≤ a) (hb : a ≤ 1)
    (hx : 7/10 ≤ |x|) (hy : |y - 1/2| ≤ 1/1000) :
    17/50 < |a * (1-x) / 2 - y| := by
  obtain ⟨l,r⟩ := abs_le.mp hy
  rcases le_abs.mp hx with h|h
  · apply lt_of_lt_of_le _ (neg_le_abs _)
    nlinarith
  · apply lt_of_lt_of_le _ (le_abs_self _)
    nlinarith

/-- Any incoherent mixture of the two orders before the last contact. -/
theorem mixture (p t : ℝ) (hp : |p - 1/2| ≤ 1/1000) (ht : 0 ≤ t) (hu : t ≤ 1) :
    |(1-t)*p + t*(1-p) - 1/2| ≤ 1/1000 := by
  obtain ⟨l,r⟩ := abs_le.mp hp
  apply abs_le.mpr
  constructor <;> nlinarith [mul_nonneg (sub_nonneg.mpr hu) (sub_nonneg.mpr l),
    mul_nonneg (sub_nonneg.mpr hu) (sub_nonneg.mpr r)]

theorem distinguish (a w : ℝ) (n : ℕ) (y : ℕ → ℝ)
    (ha : 99/100 ≤ a) (hb : a ≤ 1) (hc : |Real.cos w| ≤ 1/125)
    (hy : ∀ k, |y k - 1/2| ≤ 1/1000) :
    17/50 < |hit a w n - y n| ∨ 17/50 < |hit a w (n+1) - y (n+1)| := by
  rcases large w hc n with h|h
  · exact Or.inl (isolated _ _ _ ha hb h (hy n))
  · exact Or.inr (isolated _ _ _ ha hb h (hy (n+1)))

def gap (a w : ℝ) (n : ℕ) :=
  hit a w (n+1) - (hit a w 1 + (1 - 2 * hit a w 1) * hit a w n)

theorem first (a w : ℝ) : hit a w 1 = a * (1 - Real.cos w) / 2 := by
  simp [hit, phase]

theorem forcing (a w : ℝ) (n : ℕ) :
    gap a w (n+2) - 2 * Real.cos w * gap a w (n+1) + gap a w n =
      -2 * hit a w 1 * (1-a) * (1-Real.cos w) := by
  unfold gap
  rw [first]
  unfold hit
  rw [recurrence w (n+1), recurrence w n]
  ring

/-- No tuning of either price is necessary. If the first visit genuinely
    splits the two readings, no three successive stops can all agree
    with copying just the first answer. -/
theorem any_split (a w : ℝ) (n : ℕ) (hl : 0 < hit a w 1) (hr : hit a w 1 < 1) :
    ¬ (gap a w n = 0 ∧ gap a w (n+1) = 0 ∧ gap a w (n+2) = 0) := by
  rintro ⟨h0,h1,h2⟩
  have f := forcing a w n
  rw [h2,h1,h0] at f
  have hn : 1 - Real.cos w ≠ 0 := by
    intro h
    rw [first,h] at hl
    linarith
  have ha : 1-a = 0 := by
    have h : (-2 * hit a w 1) * (1-a) = 0 :=
      (mul_eq_zero.mp (by linarith only [f] :
        (-2 * hit a w 1) * (1-a) * (1-Real.cos w) = 0)).resolve_right hn
    exact (mul_eq_zero.mp h).resolve_left (by linarith)
  have ae : a = 1 := by linarith
  subst a
  rw [first] at hl hr
  have hpos : 0 < 1 - Real.cos w ^ 2 := by nlinarith
  unfold gap at h0 h1
  rw [first] at h0 h1
  unfold hit at h0 h1
  rw [recurrence w n] at h1
  have hz : (1 - Real.cos w ^ 2) * phase w n = 0 := by
    linear_combination 2 * h1 - 2 * Real.cos w * h0
  have zero := (mul_eq_zero.mp hz).resolve_left hpos.ne'
  rw [zero] at h0
  have next : phase w (n+1) = 0 := by linarith
  have hi := invariant w n
  rw [zero, next] at hi
  linarith

assert_no_sorry forcing
assert_no_sorry any_split
assert_no_sorry recurrence
assert_no_sorry invariant
assert_no_sorry large
assert_no_sorry mixture
assert_no_sorry distinguish

end
end ReciprocalSeamV5.PairWindow
