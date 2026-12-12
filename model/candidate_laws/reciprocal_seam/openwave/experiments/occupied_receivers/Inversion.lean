import Std

/- The variables are additive signed differences. No spectral grid is assumed.
   Exchanging a product into a double exposes the negative of its partner. -/
namespace ReciprocalSeam.OccupiedReceivers

variable {K : Type} [Lean.Grind.Field K]

theorem inverse (u l d a b : K) (birth : u + l = d)
    (first : u - d = a) (second : l - d = b) :
    u = -b ∧ l = -a ∧ d = -(a+b) := by
  grind

theorem two_different (u l d a b : K)
    (left : u - d = a) (right : l - d = b) (distinct : a ≠ b) :
    u ≠ l := by
  grind

theorem no_split (u l d e : K) (birth : u + l = d)
    (one : u - d = e) (other : l - d = 0) (signal : e ≠ 0) :
    u = 0 ∧ l = d ∧ d = -e ∧ ¬ (u + u = d ∧ l + l = d) := by
  grind

/-- The packet trace is tested on a separate prepared sender. -/
theorem colour_prediction (u l d c y : K) (birth : u + l = d)
    (trace : c + c + c + u + l = 0) (delivery : c - d = y) :
    3 * y = -(4 * d) := by
  grind

/-- Direct converse, independent of a prior trace assumption. -/
theorem colour_recovery (u l d c y : K) (birth : u + l = d)
    (delivery : c - d = y) (measured : 3 * y = -(4 * d)) :
    c + c + c + u + l = 0 := by
  grind

end ReciprocalSeam.OccupiedReceivers
