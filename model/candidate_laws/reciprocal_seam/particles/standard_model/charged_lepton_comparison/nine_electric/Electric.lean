import Mathlib.Tactic.Ring

/-! Integer work of the fixed trivalent apertures. These compare electric
squares in thirds of a charge. Divide by 36 for the c4 work. -/

namespace ReciprocalSeam.NineElectric

def pair (t x : ℤ) : ℤ := x * (3 - t)^2 + (2 - x) * t^2 + 2*t

def excess (d l x z : ℤ) : ℤ :=
  9*d*(x*(x-1) + z*(z-1)) + 9*l*(x+z-2)*(x+z-3)

theorem split (d l x z : ℤ) :
    (pair 1 x + (3*x-3)^2) + (pair 1 z + (3*z-3)^2) +
      2*(3*(x+z)-7)^2 = 16 + excess 1 2 x z ∧
    (pair 1 x + (3*x-3)^2 + (3*x-2)^2) +
      (pair 1 z + (3*z-3)^2 + (3*z-2)^2) +
      (3*(x+z)-6)^2 = 16 + excess 2 1 x z ∧
    (pair 0 x + (3*x-3)^2 + (3*x-2)^2 + (3*x-1)^2) +
      (pair 0 z + (3*z-3)^2 + (3*z-2)^2 + (3*z-1)^2) +
      (3*(x+z)-8)^2 + (3*(x+z)-7)^2 = 33 + excess 3 2 x z ∧
    (pair 1 x + 2*(3*x-3)^2 + (3*x-2)^2) +
      (pair 1 z + 2*(3*z-3)^2 + (3*z-2)^2) +
      2*(3*(x+z)-6)^2 = 16 + excess 3 2 x z ∧
    excess d l 1 1 = 0 ∧ excess d l 2 0 = 18*d ∧ excess d l 2 1 = 18*d := by
  unfold pair excess
  repeat' first | constructor | ring

/-- On an all-positive arm t extra thirds lie beyond each weak leaf.
The linear coefficient left over after matching two and three lowers
must vanish for the six-term tag to have a single price. -/
def mismatch (d l t : ℤ) : ℤ :=
  2*t + 4*t*d + d*(d+1) + 2*(4*t+2*d)*l + l*(l+1) - 3*(1+d+5*l)

/-- Two arms of this kind cannot fit in a budget of fifteen positives.
Any arm that fits has d ≤ 7, l ≤ 15 and t ≤ 3. -/
theorem all_positive :
    ∀ (d : Fin 8) (l : Fin 16) (t : Fin 4),
    0 < d.val → 0 < l.val → 2*d.val + l.val + 4*t.val ≤ 15 →
    mismatch d.val l.val t.val = 0 →
    d.val = 3 ∧ l.val = 2 ∧ t.val = 0 := by
  decide +kernel

end ReciprocalSeam.NineElectric
