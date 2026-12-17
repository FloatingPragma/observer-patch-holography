import Mathlib.Data.Real.Basic
import Mathlib.Data.Fintype.Card
import Mathlib.Data.Fintype.Prod
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.EchoAtlas

/-- Single mirror times identify the delay and the leg. -/
theorem single (r w r' w' : ℕ)
    (first : 2*r+w = 2*r'+w') (second : 2*r+2*w+1 = 2*r'+2*w'+1) :
    r = r' ∧ w = w' := by omega

/-- Four or more visits cannot enter the mixed bin. Any additional
wait after the mandatory first visit to each port is nonnegative. -/
theorem later (a b u v first last n waits : ℕ) (ha : a ≤ 2) (hb : b ≤ 2)
    (hf : first = a ∨ first = b) (hl : last = a ∨ last = b)
    (pa : 0 < a) (pb : 0 < b) (extra : 4 ≤ n) (hw : u+v ≤ waits) :
    a+u+b+v+1 < first+last+(n-1)+waits := by omega

/-- Terms odd at both mirrors are the only surviving contrasts. -/
theorem signs (a b c d : ℝ) :
    ((a+b+c+d)-(a+b-c-d)-(a-b+c-d)+(a-b-c+d))/4=d := by ring

/-- No division by a faint return is needed to compare squared ratios. -/
theorem cancel (x y r s a b t g : ℝ) :
    (2*g*x*y*r*s*t)^2*a*b =
      4*(g*x^2*r^2*a)*(g*y^2*s^2*b)*t^2 := by ring

/-- Two responses with a common electric term and an inverted report
determine the contact bit whenever the forced report is detectable. -/
theorem contact (x y a b k : ℝ) (hk : k ≠ 0)
    (h : (x+k*a)-(x-k*a)=(y+k*b)-(y-k*b)) : a=b := by
  apply mul_left_cancel₀ hk
  linarith

/-- Five separated station contrasts cannot be fitted by two binary
arrival records, even using arbitrary conversion functions and a
fixed additive instrument delay at each station. -/
theorem five (P W delay : Fin 5 → ℝ) (p w : Fin 5 → Bool)
    (u v : Bool → ℝ) (eps : ℝ)
    (apart : ∀ i j, i ≠ j → 4*eps < |(P i-W i)-(P j-W j)|)
    (hp : ∀ i, |P i-u (p i)-delay i| ≤ eps)
    (hw : ∀ i, |W i-v (w i)-delay i| ≤ eps) : False := by
  have inj : Function.Injective (fun i => (p i,w i)) := by
    intro i j h
    have h₁ : p i = p j := congrArg Prod.fst h
    have h₂ : w i = w j := congrArg Prod.snd h
    have ax := abs_le.mp (hp i)
    have bx := abs_le.mp (hw i)
    have ay := abs_le.mp (hp j)
    have by' := abs_le.mp (hw j)
    rw [h₁] at ax
    rw [h₂] at bx
    by_contra ij
    apply (not_le.mpr (apart i j ij))
    apply abs_le.mpr
    constructor <;> linarith
  have size := Fintype.card_le_of_injective _ inj
  simp at size

/- A division-free certificate for the three moves on P,V,X,T.
The numerical premises are intervals on the six colour distances
after taking successive differences, with all errors included. -/
theorem pairBound (b x y : ℝ) (hb : |b| ≤ 4474/10000) :
    -(4474/10000)*(x^2+y^2) ≤ 2*b*x*y := by
  have h := abs_le.mp hb
  have ha : 0 ≤ b + 4474/10000 := by linarith [h.1]
  have hc : 0 ≤ 4474/10000 - b := by linarith [h.2]
  linarith [mul_nonneg ha (sq_nonneg (x+y)),mul_nonneg hc (sq_nonneg (x-y))]

theorem threeMoves (a b c d e f x y z : ℝ)
    (ha : 9998/10000 ≤ a) (hb : 9998/10000 ≤ b) (hc : 9998/10000 ≤ c)
    (hd : |d| ≤ 4474/10000) (he : |e| ≤ 4474/10000) (hf : |f| ≤ 4474/10000) :
    (105/1000)*(x^2+y^2+z^2) ≤
      a*x^2+b*y^2+c*z^2+2*d*x*y+2*e*x*z+2*f*y*z := by
  linarith [mul_le_mul_of_nonneg_right ha (sq_nonneg x),
    mul_le_mul_of_nonneg_right hb (sq_nonneg y),
    mul_le_mul_of_nonneg_right hc (sq_nonneg z),
    pairBound d x y hd, pairBound e x z he, pairBound f y z hf]

assert_no_sorry pairBound
assert_no_sorry threeMoves
assert_no_sorry single
assert_no_sorry later
assert_no_sorry signs
assert_no_sorry cancel
assert_no_sorry contact
assert_no_sorry five
end ReciprocalSeamV4.EchoAtlas
