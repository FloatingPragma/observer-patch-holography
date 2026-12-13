import Lean

/-!
Scalar implications of the support comparison. The normalized overlaps,
three possible work changes and calibrated quadratures are hypotheses.
-/

namespace ReciprocalSeam.WeakStores
open Lean.Grind OrderedRing

variable {F : Type} [CommRing F]

/-- Recover both signed work and the rate of *either* transfer.
A zero first moment on its own does not force a zero rate. -/
theorem payment (plus minus idle c s x y q : F)
    (norm : plus+minus+idle = 1)
    (hx : x = c*plus+c*minus+idle)
    (hy : y = s*plus-s*minus) :
    q*y = s*(q*plus-q*minus) ∧
    q*q*(1-x) = (1-c)*(q*q*plus+q*q*minus) := by
  constructor <;> grind

/-- Two independently addressed meters determine both terms of the
energy moment, with no division by the sign of a transfer. -/
theorem moment (a b u v x y s q : F)
    (left : q*x = s*u) (right : q*y = s*v) :
    q*(a*x+b*y) = s*(a*u+b*v) := by
  grind

/-- Finite implication for each of the two birth orders on a calibrated
baseline. At equal and opposite payments the complete work channel is blind. -/
theorem charge (k field rest idle live meter gain : F)
    (balance : k = rest+field+idle+live)
    (read : gain*live = meter) :
    gain*rest = gain*(k-field-idle)-meter := by
  grind

variable [LE F] [LT F] [Std.IsLinearOrder F] [Std.LawfulOrderLT F] [OrderedRing F]

/-- Unbalanced branch amplitudes cannot increase the contrast beyond
the magnitude of the normalized overlap. -/
theorem unequal (a b x z : F)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hz : 0 ≤ z) (h : x ≤ z) :
    2*a*b*x ≤ (a*a+b*b)*z := by
  have sq : 0 ≤ (a-b)*(a-b) := by
    by_cases h : 0 ≤ a-b
    · exact mul_nonneg h h
    · have hp : 0 ≤ b-a := by grind
      have := mul_nonneg hp hp
      grind
  have := mul_nonneg sq hz
  have := mul_nonneg (mul_nonneg ha hb) (show 0 ≤ z-x by grind)
  grind

/-- Add one opposite outcome with its full weight. Iterate from 0,0.
No lower bound on the probability of the outcome is required. -/
theorem extend (a w total mass bound : F)
    (ha : bound ≤ a) (hw : 0 ≤ w) (prior : mass*bound ≤ total) :
    (mass+w)*bound ≤ total+w*a := by
  have := mul_nonneg hw (show 0 ≤ a-bound by grind)
  grind

end ReciprocalSeam.WeakStores
