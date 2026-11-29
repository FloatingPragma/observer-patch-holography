import Mathlib.Tactic

namespace OPH.MamenasVisser.NativeLoop

abbrev Loc := Fin 3 → ℚ

def inner (a b : Loc) : ℚ := a 0 * b 0 + a 1 * b 1 + a 2 * b 2

/-- Dividing by eight includes the squared normalizations of the three edge rays. -/
def cycle (a b c : Loc) : ℚ := inner a b * inner b c * inner c a / 8

theorem triangle (p q r : ℚ) :
    cycle ![1,p,0] ![0,1,q] ![r,0,1] = p*q*r/8 := by
  simp [cycle, inner]

theorem fold (p q r : ℚ) :
    cycle ![1,p,0] ![0,1,q] ![1,r,0] = p*r*(1+r*p)/8 := by
  simp [cycle, inner]

theorem triangle_negative : cycle ![1,-1,0] ![0,1,-1] ![-1,0,1] = -(1/8) := by
  rw [triangle]
  norm_num

theorem folded_negative : cycle ![1,-1,0] ![0,1,-1] ![1,-1,0] = 1/4 := by
  rw [fold]
  norm_num

/-- A retained dichotomic Lüders record weights any later effect by its Jordan product
with the signed involution. The formula also applies to subnormalized inputs. -/
theorem signed_luders_numerator {A : Type*} [Ring A] (s x : A) :
    (1+s)*x*(1+s) - (1-s)*x*(1-s) = 2*(s*x+x*s) := by
  noncomm_ring

end OPH.MamenasVisser.NativeLoop
