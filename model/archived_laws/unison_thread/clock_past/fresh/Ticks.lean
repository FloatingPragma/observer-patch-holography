import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Finite implications of the axis brackets in Thread L3-1663001.
Use the central proper tick as unit and write u = t - r, v = t + r.
The bracket inequalities require both preservation and reflection of the
chosen order on the axis. In particular the missing comparisons supply the
strict sides. No matching of equal label times across homes is assumed.
The link to proper time is a separate metric premise. In a flat conformal
chart with F ≥ 1, speed below one gives Δτ ≤ Δt. The squared budget below
can also be supplied by integrating the causal speed bound. Only the finite
segment algebra is proved here, not the metric inference from the journal.
-/

namespace Thread.Ticks

/-- A close between the preceding and next axis thresholds. -/
def Bracket (t r lower upper early late : ℝ) : Prop :=
  lower ≤ t - r ∧ t - r < upper ∧ early < t + r ∧ t + r ≤ late

/-- Two closes share the same four thresholds. Strictness at one end
of each null-coordinate comparison makes the bound on time strict. -/
theorem shared_width {s r t R a b c d width : ℝ}
    (first : Bracket s r a b c d) (last : Bracket t R a b c d)
    (retarded : b - a ≤ width) (advanced : d - c ≤ width) :
    t - s < width := by
  obtain ⟨h₁, _, h₂, _⟩ := first
  obtain ⟨_, h₃, _, h₄⟩ := last
  linarith

/-- A = 0, B = 1279. The recorded brackets of B:67 and B:69 have
p = 58 and f = 79. The estimates on B concern its two consecutive
proper-time increments. They do not claim a reading on B:68. -/
theorem fresh_gap {t67 r67 t69 r69 a58 a59 a78 a79 τ67 τ68 τ69 δ : ℝ}
    (first : Bracket t67 r67 a58 a59 a78 a79)
    (last : Bracket t69 r69 a58 a59 a78 a79)
    (past : a59 - a58 ≤ 1 + δ) (future : a79 - a78 ≤ 1 + δ)
    (proper : τ69 - τ67 ≤ t69 - t67)
    (one : 1 - δ ≤ τ68 - τ67) (two : 1 - δ ≤ τ69 - τ68) :
    t69 - t67 < 1 + δ ∧ 1 / 3 < δ := by
  have lt := shared_width first last past future
  exact ⟨lt, by linarith⟩

/-- For a displacement of length d the radial change has magnitude
at most d. A conformal slowdown F ≥ 1 preserves this squared bound. -/
theorem piece {dt dr d τ F : ℝ} (slow : 1 ≤ F)
    (radial : dr ^ 2 ≤ d ^ 2)
    (metric : (F * τ) ^ 2 ≤ dt ^ 2 - d ^ 2) :
    τ ^ 2 ≤ (dt - dr) * (dt + dr) := by
  have sq : 1 ≤ F ^ 2 := by nlinarith
  rw [mul_pow] at metric
  nlinarith [mul_le_mul_of_nonneg_right sq (sq_nonneg τ)]

/-- Concatenation preserves the budget. The null-coordinate increments
telescope on a finite subdivision. No radial direction need be fixed. -/
theorem join {u v x y τ σ : ℝ}
    (hu : 0 ≤ u) (hv : 0 ≤ v) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (left : τ ^ 2 ≤ u * v) (right : σ ^ 2 ≤ x * y) :
    (τ + σ) ^ 2 ≤ (u + x) * (v + y) := by
  have prod := mul_le_mul left right (sq_nonneg σ) (mul_nonneg hu hv)
  have cross : 2 * τ * σ ≤ u * y + v * x := by
    by_contra! bad
    have nonneg := add_nonneg (mul_nonneg hu hy) (mul_nonneg hv hx)
    have pos := mul_pos (sub_pos.mpr bad)
      (add_pos_of_pos_of_nonneg (lt_of_le_of_lt nonneg bad) nonneg)
    nlinarith only [pos, prod, sq_nonneg (u * y - v * x)]
  nlinarith

/-- A chain of arbitrary finite length. For each step the second
coordinate is Δu and the third is Δv. -/
theorem chain (steps : List (ℝ × ℝ × ℝ))
    (valid : ∀ s ∈ steps, 0 ≤ s.2.1 ∧ 0 ≤ s.2.2 ∧ s.1 ^ 2 ≤ s.2.1 * s.2.2) :
    0 ≤ (steps.map (fun s => s.2.1)).sum ∧
    0 ≤ (steps.map (fun s => s.2.2)).sum ∧
    (steps.map (fun s => s.1)).sum ^ 2 ≤
      (steps.map (fun s => s.2.1)).sum * (steps.map (fun s => s.2.2)).sum := by
  induction steps with
  | nil => simp
  | cons h t ih =>
    have hh := valid h (by simp)
    have rest := ih (fun x hx => valid x (List.mem_cons_of_mem _ hx))
    simp only [List.map_cons, List.sum_cons]
    exact ⟨add_nonneg hh.1 rest.1, add_nonneg hh.2.1 rest.2.1,
      join hh.1 hh.2.1 rest.1 rest.2.1 hh.2.2 rest.2.2⟩

/-- Upper widths can come from clock envelopes rather than exact labels. -/
theorem strict_budget {du dv τ U V : ℝ}
    (hu : 0 ≤ du) (hv : 0 ≤ dv) (retarded : du < U) (advanced : dv < V)
    (proper : τ ^ 2 ≤ du * dv) :
    τ ^ 2 < U * V := by
  have x := mul_le_mul_of_nonneg_right retarded.le hv
  have y := mul_lt_mul_of_pos_left advanced (lt_of_le_of_lt hu retarded)
  exact lt_of_le_of_lt (proper.trans x) y

/-- An affine unit-rate axis with arbitrary offset a. Labels are real
casts to avoid truncated subtraction. The proper interval is at least
j - i on a nominal or faster B clock. Equality of the width product and
squared tick count is already inconsistent because the upper bound is strict. -/
theorem nominal_impossible {i j pi pj fi fj a s r t R τ : ℝ}
    (time : i ≤ j) (first : Bracket s r (a + pi) (a + pi + 1) (a + fi - 1) (a + fi))
    (last : Bracket t R (a + pj) (a + pj + 1) (a + fj - 1) (a + fj))
    (u : 0 ≤ (t - R) - (s - r)) (v : 0 ≤ (t + R) - (s + r))
    (proper : τ ^ 2 ≤ ((t - R) - (s - r)) * ((t + R) - (s + r)))
    (ticks : j - i ≤ τ)
    (gap : (pj + 1 - pi) * (fj - fi + 1) ≤ (j - i) ^ 2) : False := by
  obtain ⟨p, _, f, _⟩ := first
  obtain ⟨_, p', _, f'⟩ := last
  have upper := strict_budget u v
    (show (t - R) - (s - r) < pj + 1 - pi by linarith)
    (show (t + R) - (s + r) < fj - fi + 1 by linarith) proper
  have nonneg : 0 ≤ j - i := sub_nonneg.mpr time
  have lower : (j - i) ^ 2 ≤ τ ^ 2 := by
    nlinarith only [mul_nonneg (sub_nonneg.mpr ticks)
      (add_nonneg (nonneg.trans ticks) nonneg)]
  exact (not_lt_of_ge (gap.trans lower)) upper

assert_no_sorry shared_width
assert_no_sorry fresh_gap
assert_no_sorry piece
assert_no_sorry join
assert_no_sorry chain
assert_no_sorry strict_budget
assert_no_sorry nominal_impossible

end Thread.Ticks
