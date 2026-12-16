import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Q and BK, first write. The observed slope table and the common point
calibration in q_positive.md supply the coefficients and range bounds.
No identification of the recorded entropies with spherical regions is proved. -/

namespace ReciprocalSeam.QPositive
open Real
noncomputable section

def form (a β u v : ℝ) := (1-a)*u^2 + a*v^2 + β*(v-u)^2

/-- Unit static response puts any symmetric scalar two-time form in this family. -/
theorem normalized {c d e : ℝ} (h : c + 2*d + e = 1) (u v : ℝ) :
    c*u^2 + 2*d*u*v + e*v^2 = form (d+e) (-d) u v := by
  unfold form
  linarith only [congrArg (· * u^2) h]

theorem positive (a β : ℝ) :
    (∀ u v, 0 ≤ form a β u v) ↔ a^2 ≤ a+β := by
  constructor
  · intro h
    have p := h (-a) (1-a)
    unfold form at p
    linarith only [p]
  · intro h u v
    unfold form
    linarith only [sq_nonneg ((1-a)*u + a*v),
      mul_nonneg (sub_nonneg.mpr h) (sq_nonneg (v-u))]

/-- b0,b1,b3 are nonnegative kernel means on the indexed faces. rest is
the weighted contribution of the six remaining gaining faces. The last
three fields are consequences of the point-calibrated paths. -/
structure Kernel where
  b0 : ℝ
  b1 : ℝ
  b3 : ℝ
  rest : ℝ
  p0 : 0 ≤ b0
  p1 : 0 ≤ b1
  p3 : 0 ≤ b3
  pr : 0 ≤ rest
  near0 : b0 ≤ b3 + 3
  near1 : b1 ≤ b3 + 3
  budget : |52*b3 + rest - 32*b0 - 34*b1| ≤ 204

def U (k : Kernel) := 52*k.b3 + k.rest - 32*k.b0 - 34*k.b1
def L (k : Kernel) := 52*k.b3 + k.rest + 4*k.b0 + 2*k.b1
def response (k : Kernel) (a β : ℝ) := a*U k + β*L k

private theorem nonnegL (k : Kernel) : 0 ≤ L k := by
  unfold L
  linarith only [k.p0, k.p1, k.p3, k.pr]

/-- Once a ≥ 2 the gain on face 3 alone pays for both possible losses. -/
theorem large (k : Kernel) {a β : ℝ} (h : a^2 ≤ a+β) (ha : 2 ≤ a) :
    -648 ≤ response k a β := by
  have base : 52*a^2*k.b3 + (4*a^2-36*a)*k.b0 + (2*a^2-36*a)*k.b1 ≤
      response k a β := by
    have p := mul_nonneg (sub_nonneg.mpr h) (nonnegL k)
    unfold response U L at *
    linarith only [p, mul_nonneg (sq_nonneg a) k.pr]
  apply le_trans _ base
  rcases le_total a 9 with small|big
  · have h0 : 4*a^2-36*a ≤ 0 := by nlinarith
    have h1 : 2*a^2-36*a ≤ 0 := by nlinarith
    have h3 : 0 ≤ 58*a^2-72*a := by nlinarith
    linarith only [mul_le_mul_of_nonpos_left k.near0 h0,
      mul_le_mul_of_nonpos_left k.near1 h1, mul_nonneg h3 k.p3, sq_nonneg (a-6)]
  · have h0 : 0 ≤ 4*a^2-36*a := by nlinarith
    have h1 : 0 ≤ 2*a^2-36*a+162 := by nlinarith [sq_nonneg (a-9)]
    have h3 : 0 ≤ 52*a^2-162 := by nlinarith
    linarith only [mul_nonneg h0 k.p0, mul_nonneg h1 k.p1, k.near1,
      mul_nonneg h3 k.p3]

theorem opposite (q bk : Kernel) {a β : ℝ} (psd : ∀ u v, 0 ≤ form a β u v) :
    response q a β ≤ 408 ∨ -648 ≤ response bk a β := by
  have h := (positive a β).mp psd
  rcases le_total a 0 with neg|pos
  · right
    have p := mul_nonneg (le_trans (sq_nonneg a) h) (nonnegL bk)
    have b := mul_nonpos_of_nonpos_of_nonneg neg (add_nonneg bk.p0 bk.p1)
    unfold response U L at *
    linarith only [p, b]
  rcases le_total a 2 with small|big
  · rcases le_total β 0 with negβ|posβ
    · left
      have budget : |U q| ≤ 204 := q.budget
      unfold response
      linarith only [mul_le_mul_of_nonneg_left (abs_le.mp budget).2 pos,
        mul_nonpos_of_nonpos_of_nonneg negβ (nonnegL q), small]
    · right
      have budget : |U bk| ≤ 204 := bk.budget
      unfold response
      linarith only [mul_le_mul_of_nonneg_left (abs_le.mp budget).1 pos,
        mul_nonneg posβ (nonnegL bk), small]
  · exact Or.inr (large bk h big)

/-- At unit transfer at least one discrepancy exceeds .2277 nats per unit p. -/
theorem gap (q bk : Kernel) {a β : ℝ} (psd : ∀ u v, 0 ≤ form a β u v) :
    0.2277 < |2*π*response q a β/8748 - log 2| ∨
    0.2277 < |2*π*response bk a β/8748 + log 2| := by
  rcases opposite q bk psd with h|h
  · left
    linarith only [mul_le_mul_of_nonneg_left h pi_pos.le, pi_lt_d6, log_two_gt_d9,
      neg_le_abs (2*π*response q a β/8748 - log 2)]
  · right
    linarith only [mul_le_mul_of_nonneg_left h pi_pos.le, pi_lt_d6, log_two_gt_d9,
      le_abs_self (2*π*response bk a β/8748 + log 2)]

assert_no_sorry normalized
assert_no_sorry positive
assert_no_sorry large
assert_no_sorry opposite
assert_no_sorry gap

end
end ReciprocalSeam.QPositive
