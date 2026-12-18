import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! The three comparisons of the finite information register C,A,B,D.
The observations are conditional means in bits. No proper geometry is assumed. -/
namespace Loom.Row

/-- The C-A and B-D differences and the outer-minus-inner mean suffice
for all normalized variations. Variables a,b,c,d are changes in seat weights. -/
theorem three (C A B D : ℝ) :
    (∀ c a b d : ℝ, c + a + b + d = 0 →
         (b+d) + (C*c + A*a + B*b + D*d) = 0) ↔
    C-A = 0 ∧ B-D = 0 ∧ (C+A-B-D)/2 = 1 := by
  constructor
  · intro all
    have x := all 1 (-1) 0 0 (by norm_num)
    have y := all 0 0 1 (-1) (by norm_num)
    have z := all 1 1 (-1) (-1) (by norm_num)
    refine ⟨?_,?_,?_⟩ <;> linarith
  · rintro ⟨x,y,z⟩ c a b d h
    have ca : C = A := by linarith
    have bd : B = D := by linarith
    have ad : A = D + 1 := by linarith
    rw [ca, bd, ad, show c = -(a+b+d) by linarith]
    ring

/-- A meter yielding the exterior indicator up to a common bias suffices. -/
theorem information (offset : ℝ) :
    ∀ c a b d : ℝ, c+a+b+d = 0 →
      (b+d) + ((offset+1)*c + (offset+1)*a + offset*b + offset*d) = 0 := by
  apply (three _ _ _ _).2
  refine ⟨?_,?_,?_⟩ <;> ring

/-- Twice the observed AC move has the correct slope only on variations
that preserve a fair outer transfer. -/
theorem raw_flip (c a b d : ℝ) (h : c+a+b+d = 0) :
    b + d + 2*c = 0 ↔ c = a := by constructor <;> intro e <;> linarith

/-- The conditional expectation of a further fresh flip is valid for every
normalized variation. This lemma does not supply the extra instrument. -/
theorem fresh_flip (c a b d : ℝ) (h : c+a+b+d = 0) :
    b + d + 2*((a+c)/2) = 0 := by linarith

assert_no_sorry three
assert_no_sorry information
assert_no_sorry raw_flip
assert_no_sorry fresh_flip

end Loom.Row
