import Init

/-!
Scalar and algebraic steps of the charge-current test. Angles, the
paired release, memory transport, finite matrix checks and apparatus
hypotheses are in the calculation and its derivation.
-/
namespace ReciprocalSeam.Guide.Current
open Lean.Grind

section
variable {F : Type} [CommRing F]

/-- Numerator of the mixed area from opposite directed differences. -/
theorem mixed (l r u v : F) :
    l*(v-r) - r*(u-l) = l*v-r*u := by grind

/-- Two planar coordinates recover four times the oriented triangle area. -/
theorem planes (y z u v : F) :
    (y-z)*(u+v)-(y+z)*(u-v) = 2*(y*v-z*u) := by grind

/-- Three independent isometric currents cannot fit on a single complex
line. Its real Gram determinant must vanish. -/
theorem planarRank (x y z a b c : F) :
    let l := x*x+a*a
    let m := y*y+b*b
    let n := z*z+c*c
    let p := x*y+a*b
    let q := y*z+b*c
    let r := z*x+c*a
    l*m*n+2*p*q*r-l*q*q-m*r*r-n*p*p = 0 := by
  dsimp
  grind

/-- Cross and dot parts of the two pulse orders. -/
theorem ports (x y z a b c : F) :
    (x*b-y*a)^2+(y*c-z*b)^2+(z*a-x*c)^2+(x*a+y*b+z*c)^2 =
    (x^2+y^2+z^2)*(a^2+b^2+c^2) := by grind

/-- Evenness under the two-state reversal forces equal diagonal entries.
The arguments represent a Hermitian effect with off-diagonal x+i y. -/
theorem evenReadout (a b x y : F) (cancel : ∀ u : F, u+u = 0 → u = 0)
    (diag : a = b) (real : x = -x) (imag : y = -y) :
    a = b ∧ x = 0 ∧ y = 0 := by
  exact ⟨diag, cancel _ (by grind), cancel _ (by grind)⟩

/-- A rank one reading with nonzero trace cannot be scalar on a doublet. -/
theorem sharp (a b x y : F) (rank : a*b = x*x+y*y)
    (live : (a+b)^2 ≠ 0) : ¬ (a = b ∧ x = 0 ∧ y = 0) := by
  grind

/-- Four times the negative-score frequency for acceptance p with
squared overlap x is p*(1-x). Opposite selections have complementary
overlaps. Their average matches the mixed comparison. -/
theorem mixedScore (p x y : F) (complements : x+y = 1) :
    p*(1-x) + p*(1-y) = p ∧ p*(1+x)+p*(1+y) = 3*p := by
  grind

/-- In the local basis columns (a,b), (-b*,a*) have equal norm
and orthogonal overlap, without determining an unobserved phase. -/
theorem twoColumns (a b c d : F) :
    (a^2+b^2+c^2+d^2 = (-c)^2+d^2+a^2+(-b)^2) ∧
    (a*(-c)+b*d+c*a+d*(-b) = 0) ∧
    (a*d-b*(-c)+c*(-b)-d*a = 0) := by grind

/-- The extra assignment exchange has a quiet equal branch. -/
theorem parity (a b g : F) :
    (g*(a-b), g*(b-a)) = (g*a-g*b, g*b-g*a) ∧
    (g*(a-b)) - (g*(b-a)) = 2*g*(a-b) := by
  constructor
  · apply Prod.ext <;> simp only <;> grind
  · grind

end

/-- Anticommuting lifts reverse the sign between the two orders. -/
theorem turns {M : Type} [Ring M] (a b : M) (skew : a*b = -(b*a)) :
    a*b+b*a = 0 := by rw [skew]; grind

end ReciprocalSeam.Guide.Current
