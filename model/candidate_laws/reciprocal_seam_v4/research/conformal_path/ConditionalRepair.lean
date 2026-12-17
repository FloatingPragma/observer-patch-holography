import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Scalar steps of Section 23 of the Yang--Mills supplement. The PDE,
the geometric hypotheses and the passage to the spectrum are analytic. -/
namespace ReciprocalSeamV4.ConditionalRepair

/-- At first contact all three coordinates are within the closed box.
The differential inequalities force each to be strictly interior. -/
theorem no_contact (D S R : ℝ)
    (d₀ : 0 ≤ D) (s₀ : 0 ≤ S) (r₀ : 0 ≤ R)
    (d : D ≤ 9/100) (s : S ≤ 3/200) (r : R ≤ 4/25)
    (hd : 3/4 * D ≤ 1/24 + 2*D^2 + 2*S*R)
    (hs : 3/2 * S ≤ (26/25)/96 + 4*D*S + 2*R*S)
    (hr : 3/2 * R ≤ (26/25)/8 + 4*D*R + 2*R^2) :
    D < 9/100 ∧ S < 3/200 ∧ R < 4/25 := by
  have sr := mul_le_mul s r r₀ (by norm_num)
  have ds := mul_le_mul d s s₀ (by norm_num)
  have dr := mul_le_mul d r r₀ (by norm_num)
  have dd := mul_le_mul d d d₀ (by norm_num)
  have rr := mul_le_mul r r r₀ (by norm_num)
  exact ⟨by nlinarith, by nlinarith, by nlinarith⟩

/-- The repair rate and physical energy floor have different units. -/
theorem two_rates (c r γ E α : ℝ)
    (hc : 57/100 ≤ c) (hr : r ≤ 4/25) (ha : 0 ≤ α)
    (hγ : c - 2*r ≤ c*γ) (hE : α*(c*γ) ≤ E) :
    25/57 ≤ γ ∧ α/4 ≤ E := by
  have lower : 1/4 ≤ c*γ := by linarith
  constructor
  · by_contra! small
    have pos : 0 < c := by linarith
    linarith [mul_lt_mul_of_pos_left small pos]
  · linarith [mul_le_mul_of_nonneg_left lower ha]

/-- A trial on an active square gives a strict lower bound on the mean. -/
theorem magnetic_witness (b m : ℝ) (pos : 0 < b) (top : b ≤ 1/16)
    (trial : 2*b*(b/6) - (b+16/3)*(b/6)^2 ≤ b*m*(18+(b/6)^2)) :
    b/108 < m := by
  by_contra! small
  have h := mul_le_mul_of_nonneg_left small (le_of_lt pos)
  have h' := mul_le_mul_of_nonneg_right h
    (show 0 ≤ 18+(b/6)^2 by nlinarith [sq_nonneg (b/6)])
  have b2 := mul_pos pos pos
  have b3 := mul_le_mul_of_nonneg_right top b2.le
  have b4 := mul_le_mul b3 top pos.le (by linarith)
  linarith [h', b2, b3, b4]

/-- Double commutation changes the weight by a squared difference. -/
theorem double_commutator (x y t : ℝ) :
    x*(x*t - t*y) - (x*t - t*y)*y = (x-y)^2*t := by ring

/-- A signal above four individual error bars forces a mixed response. -/
theorem growth (observed ε signal budget : ℝ)
    (clear : 4*ε ≤ observed) (estimate : observed - 4*ε ≤ signal)
    (control : signal^2 ≤ budget) :
    (observed - 4*ε)^2 ≤ budget := by
  have he : 0 ≤ observed - 4*ε := by linarith
  nlinarith [mul_le_mul estimate estimate he (he.trans estimate)]

/-- The time-integrated weighted gradient costs a factor of five per probe. -/
theorem weight (part whole free : ℝ) (hw : 0 ≤ whole)
    (energy : (1/4)*part^2 ≤ (4/25)*whole^2)
    (triangle : whole ≤ free + part) :
    whole ≤ 5*free := by
  have le : part ≤ (4/5)*whole := by
    by_contra! large
    have hn : 0 ≤ (4/5)*whole := by linarith
    nlinarith [mul_self_lt_mul_self hn large]
  linarith

set_option exponentiation.threshold 1024 in
set_option maxRecDepth 2048 in
/-- Normalization in the distant-square experiment, with integer comparison. -/
theorem distant :
    10000 * 25^512 * (10^8 : ℕ) < 2 * 12 * 81 * 26^512 := by norm_num

assert_no_sorry no_contact
assert_no_sorry two_rates
assert_no_sorry magnetic_witness
assert_no_sorry double_commutator
assert_no_sorry growth
assert_no_sorry weight
assert_no_sorry distant
end ReciprocalSeamV4.ConditionalRepair
