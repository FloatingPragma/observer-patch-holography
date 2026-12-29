import Mathlib.Tactic.Linarith
import Mathlib.Data.Real.Basic

/-! Flat 3+1 spacetime in null coordinates u=t+x, v=t−x (c=1).
Translate the emission to the origin and rotate the spatial axes so that a
putative future null detection lies along positive x. A faithful localization
of two incomparable receipts must preserve their incomparability. -/

namespace FastestRoutes

structure Event where
  u : ℝ
  v : ℝ
  y : ℝ
  z : ℝ

/-- Δt ≥ 0 and Δt² ≥ Δx²+Δy²+Δz² in null coordinates. -/
def Causal (p q : Event) : Prop :=
  p.u ≤ q.u ∧ p.v ≤ q.v ∧
    (q.y - p.y)^2 + (q.z - p.z)^2 ≤ (q.u - p.u) * (q.v - p.v)

def ray (s : ℝ) : Event := ⟨s, 0, 0, 0⟩

/-- Every point between the two endpoints lies on their common null generator. -/
theorem on_null_segment {a b : ℝ} {w : Event}
    (h₁ : Causal (ray a) w) (h₂ : Causal w (ray b)) :
    a ≤ w.u ∧ w.u ≤ b ∧ w = ray w.u := by
  rcases w with ⟨u, v, y, z⟩
  change a ≤ u ∧ 0 ≤ v ∧ (y-0)^2 + (z-0)^2 ≤ (u-a)*(v-0) at h₁
  change u ≤ b ∧ v ≤ 0 ∧ (0-y)^2 + (0-z)^2 ≤ (b-u)*(0-v) at h₂
  obtain ⟨hu, hv, hcone⟩ := h₁
  obtain ⟨hu', hv', _⟩ := h₂
  obtain rfl : v = 0 := le_antisymm hv' hv
  have htrans : y^2 + z^2 ≤ 0 := by simpa using hcone
  have hy : y = 0 := sq_eq_zero_iff.mp (by linarith [sq_nonneg z, sq_nonneg y])
  have hz : z = 0 := sq_eq_zero_iff.mp (by linarith [sq_nonneg y, sq_nonneg z])
  subst y
  subst z
  exact ⟨hu, hu', rfl⟩

private theorem causal_on_ray {u v : ℝ} (h : u ≤ v) : Causal (ray u) (ray v) := by
  simpa [Causal, ray] using h

/-- Two intermediate receipts in a flat future-null interval are comparable.
The contrapositive needs a common, order-reflecting identification of the two
receipts and both endpoints in this spacetime. -/
theorem null_interval_is_chain {a b : ℝ} {p q : Event}
    (hp : Causal (ray a) p) (hp' : Causal p (ray b))
    (hq : Causal (ray a) q) (hq' : Causal q (ray b)) :
    Causal p q ∨ Causal q p := by
  have ep := (on_null_segment hp hp').2.2
  have eq := (on_null_segment hq hq').2.2
  rcases le_total p.u q.u with h | h
  · left
    exact (congrArg₂ Causal ep eq).mpr (causal_on_ray h)
  · right
    exact (congrArg₂ Causal eq ep).mpr (causal_on_ray h)

end FastestRoutes
