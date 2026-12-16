import Init

/-!
Scalar parts of the paid contact and two-record calculation.
See PATH.md for the gate and SHUTTER.md for the projector argument.
-/
namespace ReciprocalSeam.PaidPath
open Lean.Grind

theorem origin (lo hi : Int) :
    let a := 3 * (lo + hi) / 2
    3*hi-a = (3*(hi-lo)+1)/2 ∧ a-3*lo ≤ 3*hi-a := by
  dsimp only
  omega

theorem unavoidable (lo hi bias bound : Int)
    (hl : bias - 3*lo ≤ bound) (hh : 3*hi - bias ≤ bound) :
    (3*(hi-lo)+1)/2 ≤ bound := by omega

theorem feed (here next remaining flag : Int) :
    (3*(remaining-flag)-next) - (3*remaining-here) + (next-here) =
    -3*flag := by omega

theorem paid (f b : Int) :
    (f+3)*(f+3) + (b-6*f-9) = f*f+b := by grind

variable {F : Type} [CommRing F]

-- V restricted to one charge is aI + bX. Its inverse interchanges a and b.
theorem pulse (a b i c s : F) (hi : i*i = -1)
    (ha : 2*a = 1-i) (hb : 2*b = 1+i) :
    4*(a*(c-i*s)*b + b*(c+i*s)*a) = 4*c ∧
    4*(a*(c-i*s)*a + b*(c+i*s)*b) = -4*s ∧
    4*(b*(c-i*s)*b + a*(c+i*s)*a) = 4*s := by
  have ab : 4*(a*b) = 2 := by grind
  have aa : 4*(a*a) = -2*i := by grind
  have bb : 4*(b*b) = 2*i := by grind
  constructor
  · grind
  constructor <;> grind

theorem counts (p a : F) :
    (p*a + (p-p*a)) + (p*a + (1-p-p*a)) = 1 ∧
    (p-p*a) + (1-p-p*a) = 1-2*p*a := by
  constructor <;> grind

theorem missed (u b c s : F) (h : c*c+s*s = 1) :
    u*c*c*(1-(b*c*c+s*s)) = u*c*c*((1-b)*c*c) ∧
    u*s*s*(1-(b*s*s+c*c)) = u*s*s*((1-b)*s*s) := by
  constructor <;> grind

theorem agreement (u v c s : F) :
    (u*c*c)*(v*s*s) = (u*s*s)*(v*c*c) := by grind

end ReciprocalSeam.PaidPath
