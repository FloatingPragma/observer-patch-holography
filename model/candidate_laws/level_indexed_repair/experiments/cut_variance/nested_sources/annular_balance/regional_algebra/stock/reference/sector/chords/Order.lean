import Mathlib.Topology.MetricSpace.Pseudo.Defs
import Mathlib.Algebra.Order.Group.MinMax
import Mathlib.Data.Real.Sqrt
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-! Optical shell order. Keep the radial path and map the angular track to
a target shortest meridian. Its arclength coordinate is the angular distance
from A capped at the smaller endpoint separation. On the unit sphere that
meridian is isometric to its interval in [0,π]. This map also descends at a
regular pole where the angular fibre collapses. The path length hypotheses
below concern ordinary isotropic optical propagation in a rotationally
symmetric domain closed under this operation, not a guided paid route. -/
namespace OPH.ChordOrder

noncomputable def cappedAngle {Ω : Type*} [PseudoMetricSpace Ω]
    (a : Ω) (target : ℝ) (p : Ω) : ℝ := min target (dist p a)

theorem cap_endpoints {Ω : Type*} [PseudoMetricSpace Ω] (a b : Ω) (t : ℝ)
    (ht : 0 ≤ t) (hb : t ≤ dist b a) :
    cappedAngle a t a = 0 ∧ cappedAngle a t b = t := by
  simp [cappedAngle, ht, hb]

theorem cap_contraction {Ω : Type*} [PseudoMetricSpace Ω] (a p q : Ω) (t : ℝ) :
    |cappedAngle a t p - cappedAngle a t q| ≤ dist p q := by
  have h := abs_min_sub_min_le_max t (dist p a) t (dist q a)
  simpa [cappedAngle] using h.trans (max_le (by simp) (abs_dist_sub_le p q a))

/-- For optical variation elements sqrt(dx²+C² dθ²), decreasing the absolute
angular variation cannot increase the length, for any radial profile C. -/
theorem variation_le (dx C small large : ℝ) (hs : 0 ≤ small) (h : small ≤ large) :
    Real.sqrt (dx^2+C^2*small^2) ≤ Real.sqrt (dx^2+C^2*large^2) := by
  apply Real.sqrt_le_sqrt
  have hh : small^2 ≤ large^2 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr h) (add_nonneg hs (hs.trans h))]
  exact add_le_add le_rfl (mul_le_mul_of_nonneg_left hh (sq_nonneg C))

theorem finite_path {ι : Type*} (s : Finset ι) (dx C small large : ι → ℝ)
    (hs : ∀ i ∈ s, 0 ≤ small i) (h : ∀ i ∈ s, small i ≤ large i) :
    ∑ i ∈ s, Real.sqrt ((dx i)^2+(C i)^2*(small i)^2) ≤
      ∑ i ∈ s, Real.sqrt ((dx i)^2+(C i)^2*(large i)^2) :=
  Finset.sum_le_sum fun i hi => variation_le _ _ _ _ (hs i hi) (h i hi)

/-- If each candidate path at the larger angle admits a compressed path at
the smaller angle, their first-arrival infima are ordered. No minimizer is
assumed; a trapped or later-arriving ray does not determine either infimum. -/
theorem first_arrival (smaller larger : Set ℝ) (good : BddBelow smaller)
    (reachable : larger.Nonempty)
    (compress : ∀ y ∈ larger, ∃ x ∈ smaller, x ≤ y) : sInf smaller ≤ sInf larger := by
  apply le_csInf reachable
  intro y hy
  obtain ⟨x,hx,hxy⟩ := compress y hy
  exact (csInf_le good hx).trans hxy

/-- Two fixed central separations u=AB, v=AC are used at both shells.
D and E may be different monotone first-arrival functions. Each shell may
have its own positive conversion and arbitrary static lapse. The four
one-sided bounds suffice when true durations are within e times their
recorded values. An error below 1/11 is impossible for (8,12) and (12,10). -/
theorem reversal_floor {u v p q e : ℝ} {D E : ℝ → ℝ}
    (first : Monotone D) (second : Monotone E) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (ab₃ : p*D u ≤ 8*(1+e)) (ac₃ : 12*(1-e) ≤ p*D v)
    (ab₄ : 12*(1-e) ≤ q*E u) (ac₄ : q*E v ≤ 10*(1+e)) :
    (1:ℝ)/11 ≤ e := by
  rcases le_total u v with huv | hvu
  · have h := mul_le_mul_of_nonneg_left (second huv) hq
    linarith
  · have h := mul_le_mul_of_nonneg_left (first hvu) hp
    linarith

/-- If B and C have unequal radial coordinates, angular compression ends at
the wrong depth. Extending radially costs at most their optical radial mismatch.
The allowances d3,d4 are in the respective caller's round-trip units, including
its conversion. No condition equating A's radius with B's is needed. -/
theorem reversal_budget (u v e d3 d4 ab3 ac3 ab4 ac4 : ℝ)
    (order3 : v ≤ u → ac3 ≤ ab3+d3) (order4 : u ≤ v → ab4 ≤ ac4+d4)
    (h3a : ab3 ≤ 8*(1+e)) (h3c : 12*(1-e) ≤ ac3)
    (h4a : 12*(1-e) ≤ ab4) (h4c : ac4 ≤ 10*(1+e)) :
    4 ≤ 20*e+d3 ∨ 2 ≤ 22*e+d4 := by
  rcases le_total u v with huv | hvu
  · right
    linarith only [order4 huv, h4a, h4c]
  · left
    linarith only [order3 hvu, h3a, h3c]

/-- At the threshold, the observed intervals permit the same ordinal ranking
BC ≤ AB ≤ AC at every shell, allowing ties. Use the measured triples in
(AB,AC,BC) order and corrected triples (8,12,8), (120/11,120/11,8),
(120/11,120/11,10). This certifies order compatibility only. -/
theorem touching :
    (12:ℝ)*(1-1/11) = 120/11 ∧ (10:ℝ)*(1+1/11) = 120/11 ∧
    (8:ℝ) ≤ 120/11 ∧ (10:ℝ) ≤ 120/11 ∧ (8:ℝ) ≤ 12 := by norm_num

assert_no_sorry cap_endpoints
assert_no_sorry cap_contraction
assert_no_sorry variation_le
assert_no_sorry finite_path
assert_no_sorry first_arrival
assert_no_sorry reversal_floor
assert_no_sorry reversal_budget
assert_no_sorry touching
end OPH.ChordOrder
