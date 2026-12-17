import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! The home detector and its two pulse settings.
Calibration, nonzero returns and the sector are hypotheses. -/
namespace ReciprocalSeamV4.HomeReturn

/-- A constant contribution to a pulse series drops out on differencing. -/
theorem cosine (a b c d z f : ℝ)
    (first : c+a = 2*z*b+f) (second : d+b = 2*z*c+f)
    (contrast : c-b ≠ 0) : ((d-c)+(b-a))/(2*(c-b)) = z := by
  apply (div_eq_iff (mul_ne_zero (by norm_num : (2:ℝ) ≠ 0) contrast)).mpr
  linarith

/-- The real and imaginary parts of the interrupted return. -/
theorem contrast (p a b u x y : ℝ)
    (one : a=p+2*u-2*x-2*y) (two : b=p+4*u-4*x) :
    u+(p-b)/4=x ∧ (p+b-2*a)/4=y := by
  exact ⟨by linarith, by linarith⟩

section Inverse
variable {K : Type*} [Field K]

/-- Fix a choice of conjugation and the phase of the first return.
The actual split used at each trial may depend on earlier readings. -/
theorem own (star : K → K) (inj : Function.Injective star) (N : ℕ)
    (r s : ℕ → K) (init : r 0=s 0) (phase : r 1=s 1)
    (split : ∀ k, 1 < k → k ≤ N → ∃ a b, a+b=k ∧ a<k ∧ b<k ∧
       r a*r b ≠ 0 ∧ star (r k)*(r a*r b)=star (s k)*(s a*s b)) :
    ∀ k, k ≤ N → r k=s k := by
  intro k
  induction k using Nat.strong_induction_on with
  | _ k ih =>
    intro h
    by_cases small : 1 < k
    · obtain ⟨a,b,_,ha,hb,nz,eq⟩ := split k small h
      rw [← ih a ha (Nat.le_trans (Nat.le_of_lt ha) h),
          ← ih b hb (Nat.le_trans (Nat.le_of_lt hb) h)] at eq
      exact inj (mul_right_cancel₀ nz eq)
    · cases k with
      | zero => exact init
      | succ n =>
        have z : n=0 := Nat.eq_zero_of_le_zero (Nat.le_of_succ_le_succ (Nat.le_of_not_lt small))
        rw [z, phase]

/-- A nonzero anchor determines a second column on either side of its peak. -/
theorem anchor (star : K → K) (inj : Function.Injective star)
    (x y a b : K) (nz : a*b ≠ 0)
    (q : star x*(a*b)=star y*(a*b) ∨ x*(a*b)=y*(a*b)) : x=y := by
  rcases q with h | h
  · exact inj (mul_right_cancel₀ nz h)
  · exact mul_right_cancel₀ nz h

omit [Field K] in
/-- Compare any two candidate evolutions on a separating family of rows. -/
theorem shift {V I : Type*} (rows : V → I → K)
    (full : Function.Injective rows) (f g : V → V)
    (shifted : ∀ v i, rows (f v) i = rows (g v) i) : f=g := by
  funext v
  exact full (funext (shifted v))

end Inverse

/-- Cancel the overall phase, price per layer and exchange contribution
from diagonal phases of three leaves. Work on real phase lifts. -/
theorem leaves (o slope correction : ℝ) :
    ((o+correction)-(o+3*slope-correction)) +
     3*((o+4*slope-correction)-(o+3*slope-correction)) = 2*correction := by
  ring

/-- An edge used only once has its crossing bit fixed by the endpoints.
This applies to either side of every edge cut in a monitored word. -/
theorem endpoints (s t j k : ℝ) (first : t=s+j) (second : t=s+k) :
    j=k := by linarith

/-- Clock conversion after registration, in one component of the
common orthogonal frame. The origins cancel. -/
theorem velocity (a b c d offset h k : ℝ)
    (first : a=c+offset) (last : b=d+offset)
    (ha : h ≠ 0) (hb : k ≠ 0) : (b-a)/h = ((d-c)/k)*(k/h) := by
  rw [first, last]
  field_simp
  ring

assert_no_sorry cosine
assert_no_sorry contrast
assert_no_sorry own
assert_no_sorry anchor
assert_no_sorry shift
assert_no_sorry leaves
assert_no_sorry endpoints
assert_no_sorry velocity
end ReciprocalSeamV4.HomeReturn
