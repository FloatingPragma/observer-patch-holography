import Mathlib.Topology.MetricSpace.Isometry
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.OpticalRecoil

/-- In the frame of an incident eigenphase, every perturbed unitary step has
bounded free detuning at any later interrogation. The metric is the vector
distance on the unit sphere; the bound requires no duration or line shape. -/
theorem free_detuning {X : Type*} [PseudoMetricSpace X] (f c : X → X)
    (x : X) (e : ℝ) (iso : Isometry c) (initial : f x = x)
    (near : ∀ y, dist (f y) (c y) ≤ e) (n : ℕ) :
    dist (f ((c^[n]) x)) ((c^[n]) x) ≤ 2 * e := by
  have inc : ∀ k : ℕ, dist (c ((c^[k]) x)) ((c^[k]) x) = dist (c x) x := by
    intro k
    induction k with
    | zero => rfl
    | succ k ih =>
      rw [Function.iterate_succ_apply']
      exact (iso.dist_eq _ _).trans ih
  have one : dist (c x) x ≤ e := by
    simpa only [initial, dist_comm x (c x)] using near x
  calc
    _ ≤ dist (f ((c^[n]) x)) (c ((c^[n]) x)) + dist (c ((c^[n]) x)) ((c^[n]) x) :=
      dist_triangle _ _ _
    _ ≤ 2 * e := by rw [inc]; linarith [near ((c^[n]) x)]

/-- Optical energies a and b on opposite massless rails determine the rest
mass whenever the struck object obeys the same relativistic shell. -/
theorem backscatter_mass (m a b : ℝ) (unequal : a - b ≠ 0)
    (shell : (m + a - b)^2 = m^2 + (a+b)^2) :
    m = 2*a*b/(a-b) := by
  apply (eq_div_iff unequal).2
  nlinarith

/-- A common retarder on all occupied matter modes cancels in recoil. -/
theorem common_retarder (moving resting offset : ℝ) :
    (moving + offset) - (resting + offset) = moving - resting := by ring

end OPH.MamenasVisser.OpticalRecoil
