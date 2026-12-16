import Init

/-!
Scalar field recurrences and the response at a controlled stop.
The oscillator model and surface extension are specified in the text.
-/
namespace ReciprocalSeam.SurfaceWake
open Lean.Grind
variable {F : Type} [CommRing F]

-- A first difference in the sine solution obeys the electric recurrence.
theorem electric (a b c d x : F) (h : c = (2-x)*b-a)
    (k : d = (2-x)*c-b) :
    d-c = (2-x)*(c-b) - (b-a) := by
  rw [k]
  grind

-- An impulsive launch and a held electric step share the same sine solution.
-- For an electric step, accumulate the readings through stop n-1.
theorem integrated (x : F) (e s p : Nat → F)
    (e0 : e 0 = 1) (e1 : e 1 = 1-x)
    (s0 : s 0 = 0) (s1 : s 1 = 1)
    (he : ∀ i, e (i+2) = (2-x)*e (i+1) - e i)
    (hs : ∀ i, s (i+2) = (2-x)*s (i+1) - s i)
    (p0 : p 0 = 0) (hp : ∀ i, p (i+1) = p i + e i)
    (n : Nat) : p n = s n := by
  have diff : ∀ i, e i = s (i+1) - s i ∧ e (i+1) = s (i+2) - s (i+1) := by
    intro i
    induction i with
    | zero =>
      have h := hs 0
      grind
    | succ i ih =>
      refine ⟨ih.2, ?_⟩
      change e (i+2) = s (i+3) - s (i+2)
      rw [he i, ih.1, ih.2]
      exact (electric _ _ _ _ x (hs i) (hs (i+1))).symm
  induction n with
  | zero => rw [p0, s0]
  | succ n ih =>
    rw [hp, ih, (diff n).1]
    grind

-- z is the measured memory factor and x is the squared singular value.
theorem memory (x z : F) :
    1-(2-x)*z+z^2 = (1-z)^2+x*z := by grind

-- Eliminate a unit path node between the rim and an open end.
theorem path (p q v : F) (h : (1+v)*q=p) :
    (1+v)*(p-q) = v*p := by grind

-- A constant shift of the static potentials leaves the variance invariant.
theorem trace (u v w : F) : ((u+w)-(v+w))^2 = (u-v)^2 := by grind

-- Cross-multiplied slope of a positive-mode electric return.
theorem slope (l v a b : F) (ha : (l+v)*a=l) (hb : (l+2*v)*b=l) :
    (l+v)*(l+2*v)*(a-b) = v*l := by grind

-- Each decaying mode and its reflected image satisfy the same vertical recurrence.
theorem folded (q d u w : F) (h : d*q=1+q^2) :
    d*(q*u+q*w) = (u+q^2*w)+(q^2*u+w) := by grind

-- p is the return factor q^(depth-3). The first echo starts at its leading lag.
theorem echo (q p t : F) (h : (1+p*q)*t=q+p) :
    (1+p*q)*(t-q) = p*(1-q^2) := by grind

-- One paired edge in the comparison between integer flow and trial potential.
theorem duality (flow a b : F) :
    flow^2 - (2*flow*(a-b)-(a-b)^2) = (flow-(a-b))^2 := by grind

-- Recover a geometric return from a mixture of two consecutive stops.
-- r is the free response, u is the weighted live mean, n is the final
-- current and t is the integrated current on the single active edge.
theorem exposure (z n t r u : F)
    (h : z*u = z*(n-t)*(1-r) + t*((1-r)-(1-z))) :
    z*(n-u) = (z*n+(1-z)*t)*r := by grind

end ReciprocalSeam.SurfaceWake
