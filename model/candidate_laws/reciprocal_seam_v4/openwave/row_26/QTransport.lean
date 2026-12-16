import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite transport on the four sharp Q closures. The incident coefficients,
zero magnetic input, trit calibration and choice of conserved price are inputs.
The recorded energy at Q is denoted by atQ to distinguish it from station R. -/

namespace ReciprocalSeam.QTransport
noncomputable section

def U (χ a b : ℝ) := χ * (a^2 + b^2)
def L (χ a b : ℝ) := χ * ((a^2 + b^2)/6 + a*b/9)
def atQ (χ a b : ℝ) := χ * (a+b)^2 / 324

theorem transport (χ a b : ℝ) : L χ a b - U χ a b / 9 = 18 * atQ χ a b := by
  unfold U L atQ
  ring

/-- Here x and y are differences of the calibrated trits at Q and R.
The signed AB and CD readings are respectively −2(x+y) and 2(y−x). -/
theorem code (x y : ℝ) :
    (-2*(x+y) + 2*(y-x))^2 = 16*x^2 ∧
    (-2*(x+y) - 2*(y-x))^2 = 16*y^2 := by
  constructor <;> ring

theorem prices {a b x y : ℝ} (χ : ℝ)
    (hx : (a+b)^2 = 16*x^2) (hy : (a-b)^2 = 16*y^2) :
    U χ a b = 8*χ*(x^2+y^2) ∧ 9*L χ a b = 8*χ*(2*x^2+y^2) := by
  unfold U L
  constructor <;> linarith only [congrArg (χ * ·) hx, congrArg (χ * ·) hy]

variable {ι : Type*} [Fintype ι]

def halfPair (p : ι → ℝ) (k : ι → ι → ℝ) :=
  (∑ i, ∑ j, p i * p j * k i j) / 2

def variance (p x : ι → ℝ) := (∑ i, p i * x i ^ 2) - (∑ i, p i * x i)^2

theorem iid (p x : ι → ℝ) (hp : ∑ i, p i = 1) :
    halfPair p (fun i j => (x i - x j)^2) = variance p x := by
  have expand (i j : ι) :
      p i * p j * (x i - x j)^2 =
      p i * x i ^ 2 * p j + p i * (p j * x j ^ 2) - (2 * (p i * x i)) * (p j * x j) := by
    ring
  unfold halfPair variance
  simp only [expand, Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum,
    ← Finset.sum_mul, hp]
  ring

private theorem linear (p : ι → ℝ) (k f g : ι → ι → ℝ) (u v : ℝ)
    (h : ∀ i j, k i j = u * f i j + v * g i j) :
    halfPair p k = u * halfPair p f + v * halfPair p g := by
  have expand (i j : ι) : p i * p j * k i j =
      u * (p i * p j * f i j) + v * (p i * p j * g i j) := by
    rw [h]
    ring
  unfold halfPair
  simp only [expand, Finset.sum_add_distrib, ← Finset.mul_sum]
  ring

/-- The two half expectations recover both variances. The proof uses only
normalization of the common weights, without assuming equal trit sign rates. -/
theorem recover (p x y : ι → ℝ) (hp : ∑ i, p i = 1) {χ : ℝ} (hχ : 0 < χ)
    (a b : ι → ι → ℝ)
    (hx : ∀ i j, (a i j + b i j)^2 = 16*(x i - x j)^2)
    (hy : ∀ i j, (a i j - b i j)^2 = 16*(y i - y j)^2) :
    let T := halfPair p (fun i j => U χ (a i j) (b i j)) / (8*χ)
    let S := 9 * halfPair p (fun i j => L χ (a i j) (b i j)) / (8*χ)
    T = variance p x + variance p y ∧ S = T + variance p x ∧
      variance p x = S - T ∧ variance p y = 2*T - S := by
  let f := fun i j => (x i - x j)^2
  let g := fun i j => (y i - y j)^2
  have u := linear p (fun i j => U χ (a i j) (b i j)) f g (8*χ) (8*χ) (by
    intro i j
    dsimp [f, g]
    rw [(prices χ (hx i j) (hy i j)).1]
    ring)
  have l := linear p (fun i j => L χ (a i j) (b i j)) f g (16*χ/9) (8*χ/9) (by
    intro i j
    dsimp [f, g]
    linarith only [(prices χ (hx i j) (hy i j)).2])
  have fx : halfPair p f = variance p x := iid p x hp
  have gy : halfPair p g = variance p y := iid p y hp
  dsimp only
  rw [u, l, fx, gy]
  refine ⟨?_, ?_, ?_, ?_⟩ <;> field_simp <;> ring

/-- Apply to the difference of two launches. Both its price and the price
of its next increment survive any number of common free steps. -/
theorem conserved {E : Type*} [AddGroup E] (step : E → E) (H : E → ℝ)
    (linear_step : ∀ x y, step (x-y) = step x - step y)
    (fixed : ∀ x, H (step x) = H x) (n : ℕ) (x : E) :
    H (step^[n] x) = H x ∧
    H (step (step^[n] x) - step^[n] x) = H (step x - x) := by
  induction n with
  | zero => exact ⟨rfl, rfl⟩
  | succ n ih =>
    rw [Function.iterate_succ_apply', fixed, ← linear_step, fixed]
    exact ih

/-- Q and BK target opposite slopes t and −t (here t = log 2). A common
coefficient on two same-sign corrections must leave one deficit, even with
separate deviations of the reported responses from the proposed model. -/
theorem opposite_error {uQ uBK lQ lBK C : ℝ} (β t : ℝ)
    (hq : |uQ| ≤ C) (hb : |uBK| ≤ C) (same : 0 ≤ lQ * lBK)
    {rQ rBK εQ εBK : ℝ} (eq : |rQ - (uQ + β*lQ)| ≤ εQ)
    (eb : |rBK - (uBK + β*lBK)| ≤ εBK) :
    t - C - εQ ≤ |rQ - t| ∨ t - C - εBK ≤ |rBK + t| := by
  rcases le_or_gt (β*lQ) 0 with h|h
  · left
    linarith only [h, (abs_le.mp hq).2, (abs_le.mp eq).2, neg_le_abs (rQ - t)]
  · right
    have prod : 0 ≤ β*lQ * (β*lBK) := by
      rw [show β*lQ * (β*lBK) = β^2 * (lQ*lBK) by ring]
      exact mul_nonneg (sq_nonneg β) same
    have pos : 0 ≤ β*lBK := nonneg_of_mul_nonneg_right prod h
    linarith only [pos, (abs_le.mp hb).1, (abs_le.mp eb).1, le_abs_self (rBK + t)]

theorem opposite {uQ uBK lQ lBK C : ℝ} (β t : ℝ)
    (hq : |uQ| ≤ C) (hb : |uBK| ≤ C) (same : 0 ≤ lQ * lBK) :
    t - C ≤ |uQ + β*lQ - t| ∨ t - C ≤ |uBK + β*lBK + t| := by
  simpa only [sub_zero] using opposite_error β t hq hb same
    (rQ := uQ + β*lQ) (rBK := uBK + β*lBK) (εQ := 0) (εBK := 0)
    (by simp) (by simp)

assert_no_sorry opposite_error
assert_no_sorry opposite
assert_no_sorry transport
assert_no_sorry code
assert_no_sorry prices
assert_no_sorry iid
assert_no_sorry recover
assert_no_sorry conserved

end
end ReciprocalSeam.QTransport
