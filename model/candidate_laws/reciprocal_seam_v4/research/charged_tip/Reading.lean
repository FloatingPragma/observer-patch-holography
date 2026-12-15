import Init

/-!
Scalar identities for the two columns, observer frequencies and guide comparison.
The construction of the invariant columns and the variational inequalities are
given separately in CONTACT.md and GUIDE.md.
-/
namespace ReciprocalSeam.ChargedTip
open Lean.Grind
variable {F : Type} [CommRing F]

/-- Characteristic polynomial of the two active columns. -/
theorem secular (g c s d m : F) (h : c^2+s^2 = 1) :
    (g*(1-c)-m)*(g*(1+c)+d-m)-(g*s)^2 =
    m^2-(2*g+d)*m+g*d*(1-c) := by
  have he : g^2*(c^2+s^2) = g^2 := by rw [h]; grind
  grind

/-- Rationalised price, keeping the denominator explicit. -/
theorem price (g c d m w : F) (hw : w^2 = 4*g^2+4*g*c*d+d^2)
    (hm : 2*m = 2*g+d-w) : (2*m)*(2*g+d+w) = 4*g*d*(1-c) := by
  rw [hm]
  grind

/-- Squared frequencies at field differences in the ratios -1, 1, 3. -/
theorem inverse (u v w a b t : F) (ha : a = u-v+w) (hb : b = u+v+w)
    (ht : t = u+3*v+9*w) :
    3*a+6*b-t = 8*u ∧ b-a = 2*v ∧ t+a-2*b = 8*w := by
  rw [ha, hb, ht]
  constructor
  · grind
  · constructor <;> grind

/-- An equal and opposite price change evades the pair experiment. -/
theorem opposed (m z : F) : (m+z)+(m-z) = m+m := by grind

/-- The factorised trial loses the tip fraction of the ordinary kinetic work. -/
theorem trial (p r k v m : F) (hp : p+r=1) :
    (v+k+m) - (p*(v+k)+r*v+m) = r*k := by
  have hv : (p+r)*v = v := by rw [hp]; grind
  have hk : (p+r)*k = k := by rw [hp]; grind
  grind

end ReciprocalSeam.ChargedTip
