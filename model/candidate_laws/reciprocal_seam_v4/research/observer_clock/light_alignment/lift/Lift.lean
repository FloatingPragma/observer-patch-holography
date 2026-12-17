import Init

/-!
Scalar checks for comparing transported bearings on a paid contact.
The experiment specifies the measured rotation tables and the supplied
action on a two-dimensional complex label.
-/
namespace ReciprocalSeam.Guide.Lift
open Lean.Grind

section
variable {F : Type} [CommRing F]

/-- Recover the squared dot product of the two vector parts from
the two cross traces. Signs of the individual lifts cancel. -/
theorem dotSquare (a b d : F) :
    2 + (4*(a*b+d)^2-1) + (4*(a*b-d)^2-1) - 8*a^2*b^2 = 8*d^2 := by grind

/-- Scalar part of a relative quaternion for the two orderings.
u is their common scalar part, v the squared norm of the common
vector part, k the squared cross product. -/
theorem orders (u v k : F) (unit : u*u+v+k = 1) :
    u*u+v-k = 1-2*k := by grind

/-- Unnormalized analyzer branch. A quaternion with scalar s
and squared vector length v has the same difference probability
on every unit input. -/
theorem analyzer (s v : F) (unit : s*s+v = 1) :
    (1-s)^2+v = 2*(1-s) := by grind

end

/-- Site-dependent frames telescope. A central operation becomes
trivial when compared in opposite orders with a further circuit. -/
theorem cancel {V : Type} (a c ai ci : V → V)
    (central : ∀ x, a (c x) = c (a x))
    (backA : ∀ x, ai (a x) = x)
    (backC : ∀ x, ci (c x) = x) (x : V) :
    ai (ci (a (c x))) = x := by rw [central, backC, backA]

/-- The order comparison also transports across the shared edge. -/
theorem transport {V : Type} (u a b ai bi d e di ei : V → V)
    (ha : ∀ x, d (u x) = u (a x))
    (hb : ∀ x, e (u x) = u (b x))
    (hia : ∀ x, di (u x) = u (ai x))
    (hib : ∀ x, ei (u x) = u (bi x))
    (x : V) : ei (di (e (d (u x)))) = u (bi (ai (b (a x)))) := by
  rw [ha, hb, hia, hib]

end ReciprocalSeam.Guide.Lift
