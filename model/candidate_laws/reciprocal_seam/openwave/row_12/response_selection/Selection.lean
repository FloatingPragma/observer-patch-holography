import Std

/-!
The chart supplies D·D = 1620, D·K D = 2016, h/(2κ) = 1/108.
The integer lemmas check the polynomial for overlapping field words after
clearing charge denominators. The field lemmas check a held comparison,
the four-setting polynomial and the elimination of a common phase alias.
-/

namespace ReciprocalSeam.ResponseSelection

/-- Negative of 108 times the phase for the three translated words.
    The arguments are scaled charges entering the three time slots. -/
def form (a b c : Int) : Int :=
  2016 * (a*a + b*b + c*c) - 3240 * (a*b + b*c)

theorem overlap (q r : Int) :
    form (2*q + 5*r) (4*q + 4*r) (5*q + 2*r) = -108 * (336*q*r) := by
  unfold form
  grind

theorem signal_null (q : Int) : form (2*q) (4*q) (5*q) = 0 := by
  simpa using overlap q 0

theorem reference_null (r : Int) : form (5*r) (4*r) (2*r) = 0 := by
  simpa using overlap 0 r

/-- An odd and an even response on the same route. -/
def reading (a b q : Int) : Int := a*q + b*q*q

theorem additive_on_two_lower (a b : Int)
    (h : reading a b (-6) = 2 * reading a b (-3)) : b = 0 := by
  unfold reading at h
  grind

/-- A single coordinate of the two banks after reversing weak orientation.
    The orientation and the matched weak reading are supplied by calibration.
    Equality at the held colour bank is a separate hypothesis. -/
theorem held_mixture {K : Type} [Lean.Grind.Field K] (w gateC gateW idle pulse : K)
    (hw : w ≠ 0)
    (weak : w * gateW + (1-w)*idle = pulse)
    (shared : w * gateC + (1-w)*idle = pulse) :
    gateC = gateW := by
  grind

/-- The first four weak settings are powers of z, with v its inverse.
    A single affine prediction of the second bank gives one of three
    possible responses on the first return. -/
theorem four_settings {K : Type} [Lean.Grind.Field K]
    (z v y a b d : K) (h : z * v = 1)
    (h0 : a + b + d = 1)
    (h1 : a + b*z + d*v = y)
    (h2 : a + b*z^2 + d*v^2 = y^2)
    (h3 : a + b*z^3 + d*v^3 = y^3) :
    (y-1) * (y-z) * (y-v) = 0 := by
  grind

/-- The two references have phases theta and -c theta / 3. If the
    first has nonzero winding n, then c is the rational -3m/n.
    Use units of one full turn and s in {-1,0,1}. -/
theorem second_reference {K : Type} [Lean.Grind.Field K]
    (theta c s n m : K)
    (h : (c+s)*theta = n)
    (g : -(c+s)*c*theta = 3*m) :
    (n*c = -3*m) ∧ (n*s - 3*m)*theta = n^2 := by
  grind

end ReciprocalSeam.ResponseSelection
