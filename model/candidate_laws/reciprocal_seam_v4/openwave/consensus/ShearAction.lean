import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite readings on a time-independent polynomial patch. The mixed stencil
uses half-step h, the outer curl half-step d. The last comparison tests a
stipulated response, without asserting uniqueness of a PDE solution. -/

namespace ReciprocalSeam.ShearAction
noncomputable section

def f (x z : ℝ) := x*z^2 - x^3/3
def g (y z : ℝ) := y*z
def cov (s x y z X Y Z : ℝ) :=
  (f x z + s*g y z)*(f X Z + s*g Y Z)/2
def K (x y z X Y Z : ℝ) := f x z * g Y Z + g y z * f X Z

theorem contrast (x y z X Y Z : ℝ) :
    cov 1 x y z X Y Z - cov (-1) x y z X Y Z = K x y z X Y Z := by
  unfold cov K
  ring

def Sxz (x y z : ℝ) := (z^2 - x^2)*y
def Syz (x _y z : ℝ) := 2*x*z^2

def mixedX (h x y z : ℝ) :=
  (K (x+h) y z x y (z+h) - K (x+h) y z x y (z-h)
   - K (x-h) y z x y (z+h) + K (x-h) y z x y (z-h))/(4*h^2)
def mixedY (h x y z : ℝ) :=
  (K x (y+h) z x y (z+h) - K x (y+h) z x y (z-h)
   - K x (y-h) z x y (z+h) + K x (y-h) z x y (z-h))/(4*h^2)

variable {h d : ℝ}

theorem biasX (hh : h ≠ 0) (x y z : ℝ) :
    mixedX h x y z = Sxz x y z - h^2*y/3 := by
  unfold mixedX K f g Sxz
  field_simp
  ring

theorem exactY (hh : h ≠ 0) (x y z : ℝ) :
    mixedY h x y z = Syz x y z := by
  unfold mixedY K f g Syz
  field_simp
  ring

def curl (u v : ℝ → ℝ → ℝ → ℝ) (d x y z : ℝ) :=
  (v (x+d) y z - v (x-d) y z - u x (y+d) z + u x (y-d) z)/(2*d)

theorem exactCurl (hd : d ≠ 0) (x y z : ℝ) :
    curl Sxz Syz d x y z = x^2 + z^2 := by
  unfold curl Sxz Syz
  field_simp
  ring

/-- An additional potential term with matching outer steps has zero curl. -/
theorem gradient (p : ℝ → ℝ → ℝ → ℝ) (d x y z : ℝ) :
    curl (fun a b c => (p (a+d) b c - p (a-d) b c)/(2*d))
         (fun a b c => (p a (b+d) c - p a (b-d) c)/(2*d)) d x y z = 0 := by
  unfold curl
  ring

def reading (h d : ℝ) := curl (mixedX h) (mixedY h) d

theorem bias (hh : h ≠ 0) (hd : d ≠ 0) (x y z : ℝ) :
    reading h d x y z = x^2 + z^2 + h^2/3 := by
  unfold reading curl
  rw [exactY hh, exactY hh, biasX hh, biasX hh]
  unfold Sxz Syz
  field_simp
  ring

theorem corrected (hh : h ≠ 0) (hd : d ≠ 0) (x y z : ℝ) :
    (4*reading h d x y z - reading (2*h) d x y z)/3 = x^2 + z^2 := by
  rw [bias hh hd, bias (mul_ne_zero two_ne_zero hh) hd]
  ring

/-- The y and time differences vanish identically for this class. -/
def lap (p : ℝ → ℝ → ℝ) (d x z : ℝ) :=
  (p (x+d) z + p (x-d) z + p x (z+d) + p x (z-d) - 4*p x z)/d^2

theorem lapSource (hd : d ≠ 0) (x z : ℝ) :
    lap (fun a b => a^2+b^2) d x z = 4 := by
  unfold lap
  field_simp
  ring

def response (κ b x z : ℝ) := κ*(x^2 + z^2 - 4*b)

theorem lapResponse (hd : d ≠ 0) (κ b x z : ℝ) :
    lap (response κ b) d x z = 4*κ := by
  unfold lap response
  field_simp
  ring

theorem equation (hd : d ≠ 0) (κ b x z : ℝ) :
    response κ b x z + b * lap (response κ b) d x z = κ*(x^2 + z^2) := by
  rw [lapResponse hd]
  unfold response
  ring

/-- An independently calibrated nonzero reference κ and a second reading. -/
theorem recover {κ b x z C : ℝ} (hk : κ ≠ 0) (hc : C = response κ b x z) :
    (κ*(x^2 + z^2) - C)/(4*κ) = b := by
  rw [hc]
  unfold response
  field_simp
  ring

variable {A₀ A₁ A₂ A₃ C₀ κ κ' b b' : ℝ}

/-- Forced rank of the three weak equations, including a homogeneous response. -/
theorem forcedRank (hk : κ ≠ 0) (h₁ : A₁ + b*A₂ = 4*κ) (h₂ : A₂ + b*A₃ = 0) :
    C₀*A₂ - 4*A₁ ≠ 0 ∨ A₃ ≠ 0 := by
  by_cases h₃ : A₃ = 0
  · left
    rw [h₃, mul_zero, add_zero] at h₂
    rw [h₂, mul_zero, add_zero] at h₁
    rw [h₂, mul_zero, zero_sub, h₁]
    exact neg_ne_zero.mpr (mul_ne_zero (by norm_num) (mul_ne_zero (by norm_num) hk))
  · exact Or.inr h₃

theorem weakUnique (hk : κ ≠ 0)
    (h₀ : A₀ + b*A₁ = κ*C₀) (h₁ : A₁ + b*A₂ = 4*κ) (h₂ : A₂ + b*A₃ = 0)
    (h₀' : A₀ + b'*A₁ = κ'*C₀) (h₁' : A₁ + b'*A₂ = 4*κ') (h₂' : A₂ + b'*A₃ = 0) :
    b = b' ∧ κ = κ' := by
  have hb : b - b' = 0 := by
    rcases forcedRank (C₀ := C₀) hk h₁ h₂ with h | h
    · have hprod : (b-b')*(C₀*A₂ - 4*A₁) = 0 := by
        calc
          _ = C₀*((A₁+b*A₂) - (A₁+b'*A₂)) - 4*((A₀+b*A₁) - (A₀+b'*A₁)) := by ring
          _ = 0 := by rw [h₁, h₁', h₀, h₀']; ring
      exact (mul_eq_zero.mp hprod).resolve_right h
    · have hprod : (b-b')*A₃ = 0 := by
        rw [sub_mul, sub_eq_zero]
        exact add_left_cancel (h₂.trans h₂'.symm)
      exact (mul_eq_zero.mp hprod).resolve_right h
  have eq := sub_eq_zero.mp hb
  rw [eq] at h₁
  exact ⟨eq, mul_left_cancel₀ (by norm_num : (4 : ℝ) ≠ 0) (h₁.symm.trans h₁')⟩

assert_no_sorry contrast
assert_no_sorry biasX
assert_no_sorry exactY
assert_no_sorry exactCurl
assert_no_sorry gradient
assert_no_sorry bias
assert_no_sorry corrected
assert_no_sorry lapSource
assert_no_sorry lapResponse
assert_no_sorry equation
assert_no_sorry recover
assert_no_sorry forcedRank
assert_no_sorry weakUnique

end
end ReciprocalSeam.ShearAction
