import Lean

/-!
Scalar algebra of the two-link rest construction. The two input columns
are orthonormal in this basis. Their early fractions are p and q. When
late arms align, the squared response for each column is the product of
its two fractions. The observer argument establishes alignment separately.
-/
namespace ReciprocalSeam.WeakRest
open Lean.Grind OrderedRing

variable {F : Type} [CommRing F]

/-- At rest the two eigenlines agree on squared response precisely when
the early fractions coincide or sum to one, over the ordered ring below. -/
theorem factor (p q : F) :
    p*(1-p)-q*(1-q) = (p-q)*(1-(p+q)) := by grind

/-- In the balanced case the centered early compression has eigenvalues
2p-1 and 2q-1. Read the squared curvature from its mean square. -/
theorem balanced (p q k : F) (balance : p+q=1) (gain : k*k=p*(1-p)) :
    k*k=q*(1-q) ∧ 8*k*k+(2*p-1)^2+(2*q-1)^2 = 2 := by
  have step := factor p q
  rw [balance] at step
  grind

/-- Rephasing or mixing middle slots cannot remove a nonzero overlap
between the extreme rows. Contract the cross matrix on the left and
right by perpendicular vectors. Conjugates are included in the bra. -/
theorem extreme (a b c d u v s t k : F)
    (tl : a*u+s*c=k) (tr : a*v+s*d=0)
    (bl : b*u+t*c=0) (br : b*v+t*d=k) :
    k*(a*c+b*d)=0 := by
  have h : b*d*(a*u+s*c)-b*c*(a*v+s*d)-a*d*(b*u+t*c)+a*c*(b*v+t*d)=0 := by
    grind
  rw [tl, tr, bl, br] at h
  grind

variable [LE F] [LT F] [Std.IsLinearOrder F] [Std.LawfulOrderLT F] [OrderedRing F]

/-- If the fractions are distinct a common curvature forces balance. -/
theorem necessary (p q k : F) (left : p*(1-p)=k*k)
    (right : q*(1-q)=k*k) (distinct : p<q) : p+q=1 := by
  have step := factor p q
  rw [left, right] at step
  apply Classical.byContradiction
  intro miss
  rcases (Std.le_total : p+q ≤ 1 ∨ 1 ≤ p+q) with h | h
  · have := mul_pos (show 0 < q-p by grind) (show 0 < 1-(p+q) by grind)
    grind
  · have := mul_pos (show 0 < q-p by grind) (show 0 < p+q-1 by grind)
    grind

end ReciprocalSeam.WeakRest
