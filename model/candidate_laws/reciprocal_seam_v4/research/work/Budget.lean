import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! First strict opening on a balanced home, using absolute electric prices.
Flux is in thirds and price in eighteenths. The initial reserve is supplied.
A payment theorem does not imply the preparation of a charged register. -/
namespace ReciprocalSeamV4.Budget

/-- The endpoint seeing negative outward flux receives the link credit. -/
def incoming (x : ℤ) : ℤ := max 0 (-x)

theorem one_copy (x : ℤ) :
    incoming x ^ 2 + incoming (-x) ^ 2 = x ^ 2 := by
  by_cases h : 0 ≤ x
  · simp [incoming, max_eq_left (neg_nonpos.mpr h), max_eq_right h]
  · have t : x ≤ 0 := by omega
    simp [incoming, max_eq_right (neg_nonneg.mpr t), max_eq_left t]

/-- The double has outward readings x,y,z, padding missing ports by zero.
The strict service on x either leaves it unchanged or sends it to x+3. -/
def credit (c x y z : ℤ) : ℤ :=
  c + incoming x ^ 2 + incoming y ^ 2 + incoming z ^ 2

def admits (c x y z : ℤ) : Prop :=
  0 ≤ credit c x y z ∧ (x + 3) ^ 2 ≤ x ^ 2 + credit c x y z

theorem first_opening (x y z : ℤ) (balance : x + y + z = -3) :
    admits 9 x y z := by
  have hx := sq_nonneg (incoming x)
  have hy := sq_nonneg (incoming y)
  have hz := sq_nonneg (incoming z)
  unfold admits credit
  constructor
  · omega
  by_cases h : 0 ≤ x
  · have cost : 0 ≤ incoming y + incoming z - (3 + x) := by
      unfold incoming
      omega
    have large : 0 ≤ incoming y + incoming z + (3 + x) := by omega
    nlinarith only [hx, mul_nonneg cost large, sq_nonneg (incoming y - incoming z),
      sq_nonneg (x - 3)]
  · nlinarith only [hx, hy, hz, h]

/-- All incoming credit is needed at (3,−3,−3). -/
theorem sharp : (3 : ℤ) + (-3) + (-3) = -3 ∧
    credit 9 3 (-3) (-3) = 27 ∧
    (3 + 3 : ℤ) ^ 2 = 3 ^ 2 + credit 9 3 (-3) (-3) := by decide

/-- With this allocation of one copy, nine is the smallest common
supplement covering every first opening at a balanced double. -/
theorem universal_min (c : ℤ) :
    (∀ x y z : ℤ, x + y + z = -3 → admits c x y z) ↔ 9 ≤ c := by
  constructor
  · intro all
    have h := (all 3 (-3) (-3) (by decide)).2
    change (36 : ℤ) ≤ 9 + (c + 0 + 9 + 9) at h
    omega
  · intro h x y z balance
    have enough := first_opening x y z balance
    unfold admits credit at *
    omega

/-- Without a balance hypothesis, a precharge blind to which side
holds the double must cover either signed shift. -/
theorem blind_min (f b : ℤ) :
    ((f + 3) ^ 2 ≤ f ^ 2 + b ∧ (f - 3) ^ 2 ≤ f ^ 2 + b) ↔
      9 + 6 * |f| ≤ b := by
  by_cases h : 0 ≤ f
  · rw [abs_of_nonneg h]
    constructor
    · rintro ⟨a, _⟩
      linarith
    · intro a
      constructor <;> linarith
  · rw [abs_of_neg (by omega : f < 0)]
    constructor
    · rintro ⟨_, a⟩
      linarith
    · intro a
      constructor <;> linarith

theorem blind_surplus (f : ℤ) :
    f ^ 2 + 18 - (9 + 6 * |f|) = (|f| - 3) ^ 2 := by
  by_cases h : 0 ≤ f
  · rw [abs_of_nonneg h]
    ring
  · rw [abs_of_neg (by omega : f < 0)]
    ring

/-- Orient f from vacancy to double. The costly strict arm reaches f−3.
On an independent contact the single labels 5,4 have charges −3,0.
Swapping them from f−3 with empty reserve reaches f and pays exactly
the least reserve required for both strict arms. -/
theorem donor (f : ℤ) (h : f ≤ 1) :
    let gain := (f - 3) ^ 2 - f ^ 2
    f - 3 + (0 - (-3)) = f ∧ gain = 9 - 6 * f ∧ 0 < gain ∧
    ∀ b : ℤ, (0 ≤ b ∧ (f - 3) ^ 2 ≤ f ^ 2 + b) ↔ gain ≤ b := by
  dsimp
  have eq : (f - 3) ^ 2 - f ^ 2 = 9 - 6 * f := by ring
  refine ⟨by omega, eq, by omega, ?_⟩
  intro b
  omega

assert_no_sorry one_copy
assert_no_sorry first_opening
assert_no_sorry sharp
assert_no_sorry universal_min
assert_no_sorry blind_min
assert_no_sorry blind_surplus
assert_no_sorry donor
end ReciprocalSeamV4.Budget
