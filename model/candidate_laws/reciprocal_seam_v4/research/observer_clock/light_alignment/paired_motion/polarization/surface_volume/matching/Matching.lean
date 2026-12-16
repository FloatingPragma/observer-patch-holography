import Init

/-!
Scalar identities in the surface matching calculation.
The operators, spectral estimates and limiting argument are in THEORY.md.
-/
namespace ReciprocalSeam.SurfaceMatching
open Lean.Grind
variable {F : Type} [CommRing F]

-- The inverse on the left cancels (1 + L²) on the right modulo L³.
theorem undo (L h left : F) :
    (1-L^2)*(((1+L^2)*left+L*h)-L*h)-left = -(L^3)*(L*left) := by
  grind

-- Uniform mode u, higher mode w, contact source v.
theorem eliminate (s e w v u a : F)
    (mode : (s-e)*w = -v) (source : v = a*(u+w)) :
    (s-e+a)*v = a*(s-e)*u := by
  grind

-- Scalar and squared-vector factors in the Clifford inverse.
theorem inverse (a r g x y : F)
    (normal : g*(r-a*a) = 1) (scalar : x = -a*g) (vector : y = g) :
    a*x+r*y = 1 ∧ a*y+x = 0 := by
  grind

-- The two orthogonal limiting components give the effective squared mass.
theorem terminal (m c b x : F)
    (price : b*(1+(m*c)^2) = m) (mix : x = c*m*b) :
    b^2+x^2 = b*m := by
  rw [mix]
  calc
    _ = b*(b*(1+(m*c)^2)) := by grind
    _ = _ := by rw [price]

-- Reconstructed constant harmonic weights at two complementary lines.
theorem residue (p q z t : F)
    (add : 2*p = z*(1+t)) (hole : 2*q = z*(1-t)) :
    2*(p+q) = 2*z := by grind

end ReciprocalSeam.SurfaceMatching
