import Mathlib.Tactic
import Mathlib.Analysis.InnerProductSpace.Basic

/-!
# Ranges to free bodies: what returned records exclude

**What is read.** Observers record at which events a body is present on a worldline, the
unsigned range to a released probe at three readings of one clock, and the squared ranges
between the three leaves of a fork and its centre.

**What is assumed.** For `return_excludes_two_geodesics`: two distinct events lie on at most
one worldline of the class (`unique`). For `unsigned_minimum`: the three readings are strictly
ordered on the clock and the two outer ranges are positive while the middle range is zero.
For `squared_range_recurrence`: none, the statement is an identity of real numbers. For
`centered_fork_bound`: the leaves are vectors of a real inner product space.

**What follows.** Two free tracers cannot both fit a return to one beacon after a collision
(`return_excludes_two_geodesics`). A range that touches zero between two positive readings has
a positive second divided difference for every strictly increasing labelling of the three
readings (`unsigned_minimum`). A vector recurrence `J₂ = q J₁ - J₀` gives a third-order identity
of squared ranges (`squared_range_recurrence`). The three squared separations of a fork are at
most three times the sum of the three squared limbs (`centered_fork_bound`).
-/

set_option autoImplicit false

namespace OPH.FreeRangeRecords

/-- If two distinct events lie on at most one worldline, a resident on the worldline `H` and a
probe launched from the beacon `B` that meet at a collision off `B` cannot return one of them to
`B` at an event off `H`. The returning body may be either of the two. -/
theorem return_excludes_two_geodesics {Worldline Event : Type*}
    (on : Worldline → Event → Prop)
    (unique : ∀ {L K : Worldline} {x y : Event}, x ≠ y →
      on L x → on L y → on K x → on K y → L = K)
    (H B resident probe : Worldline) (early collision launch back : Event)
    (ht : early ≠ collision) (bt : launch ≠ back)
    (hu : on H early) (hw : on H collision)
    (bv : on B launch) (bz : on B back)
    (clearAtCollision : ¬ on B collision) (clearAtReturn : ¬ on H back)
    (arrivedEarlier : on resident early) (met : on resident collision)
    (left : on probe launch) (hit : on probe collision)
    (oneReturned : on resident back ∨ on probe back) : False := by
  have resident_eq : resident = H := unique ht arrivedEarlier met hu hw
  rcases oneReturned with r | r
  · rw [resident_eq] at r
    exact clearAtReturn r
  · have probe_eq : probe = B := unique bt left r bv bz
    rw [probe_eq] at hit
    exact clearAtCollision hit

/-- With clock readings `a < b < c`, range zero at `b` and positive ranges `r` at `a` and `s` at
`c`, the second divided difference of the range is positive. -/
theorem unsigned_minimum {a b c r s : ℝ} (ab : a < b) (bc : b < c)
    (hr : 0 < r) (hs : 0 < s) :
    0 < 2 * (s / (c-b) - (0-r) / (b-a)) / (c-a) := by
  rw [zero_sub, neg_div, sub_neg_eq_add]
  apply div_pos
  · exact mul_pos (by norm_num) (add_pos (div_pos hs (sub_pos.mpr bc))
      (div_pos hr (sub_pos.mpr ab)))
  · exact sub_pos.mpr (lt_trans ab bc)

/-- With `a` and `b` the squared norms of two vectors and `c` their inner product, the squared
norm after two steps of the recurrence `J₂ = q J₁ - J₀` satisfies the stated third-order
identity for every real `q`. -/
theorem squared_range_recurrence (q a b c : ℝ) :
    (q^2-1)^2*b - 2*q*(q^2-1)*c + q^2*a =
    a + (q^2-1)*((q^2*b - 2*q*c + a) - b) := by ring

/-- For three vectors of a real inner product space, the three squared separations sum to at
most three times the sum of the three squared norms. -/
theorem centered_fork_bound {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]
    (u v w : V) :
    ‖u-v‖^2 + ‖v-w‖^2 + ‖u-w‖^2 ≤ 3*(‖u‖^2+‖v‖^2+‖w‖^2) := by
  have h := sq_nonneg ‖u+v+w‖
  rw [norm_add_sq_real, norm_add_sq_real, inner_add_left] at h
  rw [norm_sub_sq_real, norm_sub_sq_real, norm_sub_sq_real]
  linarith

#print axioms return_excludes_two_geodesics
#print axioms unsigned_minimum
#print axioms squared_range_recurrence
#print axioms centered_fork_bound

end OPH.FreeRangeRecords
