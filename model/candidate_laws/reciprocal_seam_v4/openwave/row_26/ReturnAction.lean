import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Linear consequences of the seven response rows in return_action.py.
The exchange probabilities, sector assumptions and detector are checked
separately. Here r₁…r₅ are ordinary readings and h holds 23 at visit 3. -/

namespace ReciprocalSeam.ReturnAction

structure Receipts (n x y a b c d r₁ r₂ r₃ r₄ r₅ h : ℝ) : Prop where
  first : 8*r₁ = 5*n+x
  second : 80*r₂ = 37*n+11*x-6*y
  third : 320*r₃ = 113*n+68*x-42*y+21*a
  fourth : 1280*r₄ = 431*n+297*x-69*y+90*a+27*b
  fifth : 20480*r₅ = 7445*n+4053*x+1010*y+813*a-1098*b+396*c-75*d
  hold : 30720*h = 8813*n+7959*x-818*y+33*a-666*b-180*c+219*d

/-- Apply to a difference of two preparations with matching reports. -/
theorem distinguish {x y a b c d : ℝ}
    (data : Receipts 0 x y a b c d 0 0 0 0 0 0) :
    x = 0 ∧ y = 0 ∧ a = 0 ∧ b = 0 ∧ c = 0 ∧ d = 0 := by
  obtain ⟨h₁,h₂,h₃,h₄,h₅,h₆⟩ := data
  refine ⟨?_,?_,?_,?_,?_,?_⟩ <;> linarith

/-- Predict the next ordinary return and the derivative per radian at
the ordinary contact from the five delays and the single intervention. -/
theorem predict {n x y a b c d r₁ r₂ r₃ r₄ r₅ h sixth slope : ℝ}
    (data : Receipts n x y a b c d r₁ r₂ r₃ r₄ r₅ h)
    (next : 81920*sixth = 26361*n+12609*x-1046*y+1341*a-2322*b+288*c+273*d)
    (variation : 61440*slope = 4453*n-2367*x+410*y-1491*a-378*b+612*c-471*d) :
    1822464*sixth = 1106611*n-2485925*r₁+976780*r₂-598191*r₃+569912*r₄+698208*r₅+1210608*h ∧
    21696*slope = -18592*n+36961*r₁+9478*r₂+5850*r₃-15376*r₄+4864*r₅-20832*h := by
  obtain ⟨h₁,h₂,h₃,h₄,h₅,h₆⟩ := data
  constructor <;> linarith

assert_no_sorry distinguish
assert_no_sorry predict

end ReciprocalSeam.ReturnAction
