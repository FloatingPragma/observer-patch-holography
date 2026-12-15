import Init

/-!
Scalar part of the price test in DISPERSION.md.
The characteristic determinant uses two contacts with a common nonzero bridge.
-/
namespace ReciprocalSeam.MatchedSupply
open Lean.Grind
variable {F : Type} [CommRing F]

/-- The active rail field pays the change of its matched main link. -/
theorem step (j c : F) :
    (3*j-c)^2 + (c-3*(j+1))^2 = (3*(j+1)-c)^2 + (c-3*(j+1)+3)^2 := by grind

/-- Characteristic determinant from the two by two block product. -/
def poly (x g k a b : F) :=
    (x^2-2*g^2-k^2)*((x-g-a)*(x+g+b)-g^2-k^2) - g^2*(2*g+b)*(2*g+a)

def cof (x g k a : F) := (x^2-2*g^2-k^2)*(x-g-a)-g^2*(2*g+a)

theorem shift (x g k a b : F) :
    poly x g k a b = poly x g k a a + (b-a)*cof x g k a := by
  unfold poly cof
  grind

/-- The measured static root factors the balanced determinant. -/
theorem balanced (x g k a m : F) (h : m*(2*g+a-m) = g*a) :
    poly x g k a a = (x^2-k^2-m^2)*(x^2-k^2-(2*g+a-m)^2) := by
  unfold poly
  grind

theorem coefficient (x g k a m : F) (h : m*(2*g+a-m) = g*a) :
    cof x g k a = (x-m)*(m^2-2*g^2)+(x^2-k^2-m^2)*(x-g-a) := by
  unfold cof
  grind

/-- At the balanced prediction the obstruction is linear in the difference of prices. -/
theorem obstruction (x g k a b m : F) (h : m*(2*g+a-m) = g*a)
    (hx : x^2 = k^2+m^2) :
    poly x g k a b = (b-a)*((x-m)*(m^2-2*g^2)) := by
  rw [shift, balanced x g k a m h, coefficient x g k a m h, hx]
  grind

/-- The inverse witness discharges cancellation without any division convention. -/
theorem iff_price (x g k a b m u : F) (h : m*(2*g+a-m) = g*a)
    (hx : x^2 = k^2+m^2) (hu : ((x-m)*(m^2-2*g^2))*u = 1) :
    poly x g k a b = 0 ↔ b = a := by
  rw [obstruction x g k a b m h hx]
  constructor
  · intro hp
    have hz : (b-a)*((x-m)*(m^2-2*g^2))*u = 0*u := by rw [hp]
    grind
  · intro he
    rw [he]
    grind

/-- Reconstruct the remote coefficient even away from the balanced prediction. -/
theorem inverse (x g k a b u : F) (h : poly x g k a b = 0)
    (hu : cof x g k a*u = 1) :
    b = a-poly x g k a a*u := by
  rw [shift] at h
  have hz : (poly x g k a a + (b-a)*cof x g k a)*u = 0*u := by rw [h]
  grind

/-- A filled tip with one hole has the opposite outward reading of its partner. -/
theorem mirrored (f n : F) :
    (f+3*n)+(-3-f+3*(1-n)) = 0 := by grind

/-- Complementing the right triplet changes the constant by this amount. -/
theorem constant (g a b : F) :
    (2*g+a)-2*(2*g+b) = a-2*b-2*g := by grind

/-- A measured oscillation frequency and the independently calibrated gain
    fix the squared tip increment. The sign comparison fixes its orientation. -/
theorem splitting (g d m h : F) (s : m+h = 2*g+d) (p : m*h = g*d) :
    (h-m)^2 = 4*g^2+d^2 := by grind

/-- Each counter can test the dispersion without supplying the pair price. -/
theorem recoil (g k m d : F) (p : (d+m)^2 = k^2+m^2)
    (q : 2*d*g = k^2-d^2) : 2*d*(g-m) = 0 := by grind

/-- A common price on every lower contributes opposite shifts to the two legs. -/
theorem offset (a b u : F) :
    (a+u)+(b-u) = a+b := by grind

/-- Halving the combined price is valid for this leg precisely at equality. -/
theorem equal_split (a b : F) : a+b = 2*a ↔ b = a := by
  constructor <;> intro <;> grind

/-- The two end intensities and the middle intensity exhaust the excess.
    Clear the four in the end intensities and the two in the middle one. -/
theorem flight (u v c s b : F) (even : u^2+v^2 = 1) (odd : c^2+s^2+b^2 = 1) :
    (u+c)^2+(v+s)^2+(u-c)^2+(v-s)^2+2*b^2 = 4 := by grind

/-- In the matched mode the signed contact costs fix the total bridge cost. -/
theorem connecting_work (m n b f w : F) (total : n+b+f = 1)
    (energy : m*n-m*b+m*f+w = m) : w = 2*m*b := by grind

end ReciprocalSeam.MatchedSupply
