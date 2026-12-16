import Init

/-!
Scalar identities for the two ordered probes, the window and the positive mode.
The network, spectral and statistical arguments are in the accompanying text.
-/

namespace ReciprocalSeam.Circulation
open Lean.Grind

variable {F : Type} [CommRing F]

-- Prices use half the squared field in units of three.
theorem triangle (f n : F) :
    (f+n)^2 - (f-n)^2 = 4*f*n := by grind

-- Reversing an oriented pair cancels its symmetric part.
theorem orders (base response : F) :
    (base+response) - (base-response) = 2*response := by grind

-- The two triples come from a single algebraic integer.
theorem normProduct (u v t : F) (ht : t*t = t+1) :
    (u+t*v)*(u+(1-t)*v) = u*u+u*v-v*v := by
  have h := congrArg (fun z => z*(v*v)) ht
  dsimp at h
  grind

-- Any chosen acceptance set on an additive coordinate. The stored increment
-- includes the sign of the edge as well as that of the direction bit.
def advance (accept : F → Bool) (x d : F) : F × F :=
  if accept (x+d) then (x+d, d) else (x, -d)

theorem inverse (accept : F → Bool) (x d : F) (hx : accept x = true) :
    let out := advance accept x d
    advance accept out.1 (-out.2) = (x, -d) := by
  by_cases h : accept (x+d) = true
  · have eq : x+d+ -d = x := by grind
    simp [advance, h, eq, hx]
  · have eq : - -d = d := by grind
    simp [advance, h, eq]

-- Apply to real and imaginary parts, then sum over undirected edges.
theorem groundEdge (a b x y : F) :
    (a*x-b*y)^2 = a*b*(x-y)^2 + (a-b)*(a*x^2-b*y^2) := by grind

-- Adding the same stock price to the active and held sectors cancels it.
theorem stock (active idle price count : F) :
    (active+price*count)-(idle+price*count) = active-idle := by grind

-- Conditional work is not the price of an unconditional preparation.
theorem account (p ok failed : F) :
    p*ok + (1-p)*failed = failed + p*(ok-failed) := by grind

-- Align the edge amplitudes with the extra integral write at the head.
theorem aligned (x p a b : F) :
    p*a*b = (a-b)*((x+p)*b+x*a) + (x+p)*b^2-x*a^2 := by grind

-- A square gives the optimum after multiplying through by the kinetic sum.
theorem optimum (k a b g t : F) (ht : t*t = b*(g+b)) :
    b*(g*k*k+b*(a-k)^2-2*a*(t-b)*k) = (t*k-b*a)^2 := by
  have h := congrArg (fun z => z*(k*k)) ht
  dsimp at h
  grind

-- Squared ranges to the central and second near anchor remove a common norm.
theorem contrast (s d t a b w : F)
    (h : t = s+d-(3*a+w*d+4*b)) :
    s+d-t-3*a-4*b = w*d := by grind

end ReciprocalSeam.Circulation
