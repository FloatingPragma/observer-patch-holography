import Mathlib.Topology.MetricSpace.Pseudo.Defs
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic

namespace OPH.BeaconRelayTime

open Finset

/-- Distance in a stationary observer reconstruction is expressed as the
minimum direct travel time in the caller's clock units. -/
theorem shortest_le_legs {X : Type*} [PseudoMetricSpace X] (p : ℕ → X)
    (n : ℕ) : dist (p 0) (p n) ≤ ∑ i ∈ range n, dist (p i) (p (i+1)) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ]
    exact le_trans (dist_triangle (p 0) (p n) (p (n+1))) (by linarith)

/-- A matched tagged relay itinerary with positive intermediate residence
takes strictly longer than a direct out-and-back signal plus the target wait.
Clock origins, SI units and the numerical horizon radius do not occur. -/
theorem echo_exceeds_direct {X : Type*} [PseudoMetricSpace X]
    (out back : ℕ → X) (m n : ℕ)
    (join : out m = back 0) (home : back n = out 0)
    (travel wait target echo : ℝ)
    (causal : (∑ i ∈ range m, dist (out i) (out (i+1))) +
      (∑ i ∈ range n, dist (back i) (back (i+1))) ≤ travel)
    (positive : 0 < wait) (clock : echo = travel + wait + target) :
    2 * dist (out 0) (out m) + target < echo := by
  have a := shortest_le_legs out m
  have b := shortest_le_legs back n
  rw [← join, home, dist_comm] at b
  linarith

end OPH.BeaconRelayTime
