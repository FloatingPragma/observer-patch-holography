import Mathlib

/-! Four signed energy preparations compared by the same two static clocks. -/
namespace OPH.ReciprocalSeam.ClockMass

/-- The squared period ratio for two fixed radii is fractional linear in
mass length. Composing with an affine energy calibration retains this form. -/
theorem difference {A B C D x y u v : ℝ}
    (hx : u * (C + D*x) = A + B*x) (hy : v * (C + D*y) = A + B*y) :
    (u-v) * (C + D*x) * (C + D*y) = (B*C-A*D)*(x-y) := by
  calc
    _ = (u*(C+D*x))*(C+D*y) - (v*(C+D*y))*(C+D*x) := by ring
    _ = _ := by rw [hx,hy]; ring

/-- Shared nuisance factors cancel in the four-point comparison.
Coincident clock readings must be rejected before forming a quotient. -/
theorem four_point {f a b c k h dF dA dB dC wF wA wB wC : ℝ}
    (fb : (f-b)*dF*dB = h*(wF-wB)) (ac : (a-c)*dA*dC = h*(wA-wC))
    (fc : (f-c)*dF*dC = h*(wF-wC)) (ab : (a-b)*dA*dB = h*(wA-wB))
    (den : dF*dA*dB*dC ≠ 0)
    (weights : (wF-wB)*(wA-wC) = k*((wF-wC)*(wA-wB))) :
    (f-b)*(a-c) = k*((f-c)*(a-b)) := by
  apply mul_right_cancel₀ den
  calc
    _ = ((f-b)*dF*dB)*((a-c)*dA*dC) := by ring
    _ = h^2*((wF-wB)*(wA-wC)) := by rw [fb,ac]; ring
    _ = k*((h*(wF-wC))*(h*(wA-wB))) := by rw [weights]; ring
    _ = _ := by rw [← fc, ← ab]; ring

theorem reservoir_cross : ((0:ℝ)-8)*(33/2-(-1/2)) =
    (-32)*((0-(-1/2))*(33/2-8)) := by norm_num

/-- Multiplying all clock evolution by a common lapse leaves its slope ratio fixed. -/
theorem common_clock_rate {a b k : ℝ} (h : k ≠ 0) :
    (k*a)/(k*b) = a/b := by
  by_cases hb : b = 0
  · simp [hb]
  · field_simp

/-- Two reporters driven by a common change of elapsed parameter agree when their
first, injective reporter is matched. No continuity of the proposed time map is needed. -/
theorem matched_hand {T A B : Type*} (first : T → A) (second : T → B)
    (faithful : Function.Injective first) {u v : T} (registered : first u = first v) :
    second u = second v := congrArg second (faithful registered)

/-- If one vacancy is conserved in a booked chamber then no preparation or
timing of its exchanges can produce two distinct vacancy marks inside it. -/
theorem one_vacancy_null {T : Type*} {vacant : T → Prop}
    (single : ∀ a b, vacant a → vacant b → a = b) {v w : T} (different : v ≠ w) :
    ¬ (vacant v ∧ vacant w) :=
  fun marks => different (single v w marks.1 marks.2)

assert_no_sorry matched_hand
assert_no_sorry one_vacancy_null
assert_no_sorry difference
assert_no_sorry four_point
assert_no_sorry reservoir_cross
assert_no_sorry common_clock_rate
end OPH.ReciprocalSeam.ClockMass
