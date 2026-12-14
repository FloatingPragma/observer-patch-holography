import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Scalar consequences of the proposed first-reply calibration.
The entropy bound and the two factorization models are hypotheses.
There is no identification with a physical area in this file. -/

namespace ReciprocalSeam.ReplyBalance

theorem balance {p p₀ s L K P : ℝ} (hp : 0 ≤ p) (href : 0 ≤ p₀) (hs : 0 ≤ s)
    (gain : K = s * (1 + 3*p₀)^2 / 24)
    (change : P = K*8/(1 + 3*p) - K*8/(1 + 3*p₀))
    (bulk : L ≤ s*(p - p₀) - 2*(p - p₀)^2) :
    L + P ≤ -(2 - 3*s)*(p - p₀)^2 := by
  have den : 0 < 1 + 3*p := by linarith
  have refDen : 0 < 1 + 3*p₀ := by linarith
  have cancel : s*(p - p₀) + P = 3*s*(p - p₀)^2 / (1 + 3*p) := by
    rw [change, gain]
    field_simp
    ring
  have cap : 3*s*(p - p₀)^2 / (1 + 3*p) ≤ 3*s*(p - p₀)^2 :=
    div_le_self (mul_nonneg (by linarith) (sq_nonneg _)) (by linarith)
  linarith only [bulk, cancel, cap]

theorem strict_balance {p p₀ s L K P : ℝ} (hp : 0 ≤ p) (href : 0 ≤ p₀)
    (hs : 0 < s) (small : s < 2/3) (distinct : p ≠ p₀)
    (gain : K = s * (1 + 3*p₀)^2 / 24)
    (change : P = K*8/(1 + 3*p) - K*8/(1 + 3*p₀))
    (bulk : L ≤ s*(p - p₀) - 2*(p - p₀)^2) :
    L + P < 0 :=
  lt_of_le_of_lt (balance hp href hs.le gain change bulk)
    (mul_neg_of_neg_of_pos (by linarith) (sq_pos_of_ne_zero (sub_ne_zero.mpr distinct)))

variable {ι : Type*}

/-- The polynomial identity holds even at zero. Ratios require nonzero factors. -/
theorem triangle {F B : ι → ι → ℝ} {g h : ι → ℝ}
    (read : ∀ i j, F i j = g i * h j * B i j)
    (symm : ∀ i j, B i j = B j i) (a b c : ι) :
    F a b * F b c * F c a = F b a * F c b * F a c := by
  simp only [read]
  rw [symm a b, symm b c, symm c a]
  ring

/-- Shared directed gains D may differ on the two orientations.
The two trials may have different station gains and symmetric kernels. -/
theorem two_trials {F G B C D : ι → ι → ℝ} {g h u v : ι → ℝ}
    (first : ∀ i j, F i j = D i j * g i * h j * B i j)
    (second : ∀ i j, G i j = D i j * u i * v j * C i j)
    (bs : ∀ i j, B i j = B j i) (cs : ∀ i j, C i j = C j i) (a b c : ι) :
    (G a b * G b c * G c a) * (F b a * F c b * F a c) =
    (G b a * G c b * G a c) * (F a b * F b c * F c a) := by
  simp only [first, second]
  rw [bs b a, bs c b, bs a c, cs a b, cs b c, cs c a]
  ring

/-- Three independent matched area measurements. The residuals include all
errors in assigning the regional entropy change to minus eta times the area. -/
theorem regional_prediction {η k x y a b c e₁ e₂ e₃ : ℝ}
    (inner : |η*a+k*(6*x+12*y)| ≤ e₁)
    (middle : |η*b+k*(48*x+42*y)| ≤ e₂)
    (outer : |η*c+k*(122*x+68*y)| ≤ e₃) :
    |η*(27*c-88*b+155*a)| ≤ 27*e₃+88*e₂+155*e₁ := by
  obtain ⟨i, j⟩ := abs_le.mp inner
  obtain ⟨l, m⟩ := abs_le.mp middle
  obtain ⟨n, o⟩ := abs_le.mp outer
  apply abs_le.mpr
  constructor <;> linarith

/-- Even a 45 percent error relative to each recorded slope does not allow
one radius ratio to fit both. Each direction uses its own positive scale. -/
theorem radius_obstruction {r u v : ℝ} (hr : 0 ≤ r)
    (ui : 100*u ≤ 145*18) (uo : 55*190 ≤ 100*r*u)
    (vi : 55*42 ≤ 100*v) (vo : 100*r*v ≤ 145*62) : False := by
  linarith [mul_le_mul_of_nonneg_left ui hr, mul_le_mul_of_nonneg_left vi hr]

assert_no_sorry regional_prediction
assert_no_sorry radius_obstruction
assert_no_sorry balance
assert_no_sorry strict_balance
assert_no_sorry triangle
assert_no_sorry two_trials

end ReciprocalSeam.ReplyBalance
