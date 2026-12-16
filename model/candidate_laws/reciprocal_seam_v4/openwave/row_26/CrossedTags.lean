import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Crossed tags at two stations with stable affine clock readings.
The delays, matched events and response equations are hypotheses.
The recovered travel interval is in the first observer's own units. -/

namespace ReciprocalSeam.CrossedTags

def stamp (offset rate t : ℝ) := offset + rate * t

/-- Two transmissions, with a common forward delay, measure the clock ratio. -/
noncomputable def ratio (Xsend₀ Xsend₁ Yrec₀ Yrec₁ : ℝ) :=
  (Yrec₁ - Yrec₀) / (Xsend₁ - Xsend₀)

/-- The reverse transmission need not be a prompt reply. -/
noncomputable def half (Xsend Xrec Ysend Yrec k : ℝ) :=
  ((Xrec - Xsend) + (Yrec - Ysend) / k) / 2

variable {x y s₀ s₁ : ℝ}

theorem rate (x₀ y₀ T : ℝ) (hx : x ≠ 0) (sep : s₁ ≠ s₀) :
    ratio (stamp x₀ x s₀) (stamp x₀ x s₁)
      (stamp y₀ y (s₀ + T)) (stamp y₀ y (s₁ + T)) = y / x := by
  have ne : stamp x₀ x s₁ - stamp x₀ x s₀ ≠ 0 := by
    rw [show stamp x₀ x s₁ - stamp x₀ x s₀ = x * (s₁ - s₀) by unfold stamp; ring]
    exact mul_ne_zero hx (sub_ne_zero.mpr sep)
  unfold ratio
  rw [div_eq_div_iff ne hx]
  unfold stamp
  ring

/-- Without reciprocity only the average of the two delays is recovered. -/
theorem average (x₀ y₀ s r T U : ℝ) (hy : y ≠ 0) (x : ℝ) :
    half (stamp x₀ x s) (stamp x₀ x (r + U))
      (stamp y₀ y r) (stamp y₀ y (s + T)) (y / x) = x * ((T + U) / 2) := by
  unfold half stamp
  rw [div_div_eq_mul_div,
    show (y₀ + y * (s + T) - (y₀ + y * r)) * x = y * ((s + T - r) * x) by ring,
    mul_div_cancel_left₀ _ hy]
  ring

theorem crossed (x₀ y₀ T r : ℝ) (hx : x ≠ 0) (hy : y ≠ 0) (sep : s₁ ≠ s₀) :
    let k := ratio (stamp x₀ x s₀) (stamp x₀ x s₁)
      (stamp y₀ y (s₀ + T)) (stamp y₀ y (s₁ + T))
    half (stamp x₀ x s₀) (stamp x₀ x (r + T))
      (stamp y₀ y r) (stamp y₀ y (s₀ + T)) k = x * T := by
  dsimp only
  rw [rate x₀ y₀ T hx sep, average x₀ y₀ s₀ r T T hy x]
  ring

variable {A B z b J C : ℝ}

theorem gains (hz : z = 8*A/5) (hb : b = J*(A+B) + C*A) (hj : J ≠ 0) :
    A = 5*z/8 ∧ B = (b-C*A)/J - A := by
  constructor
  · rw [hz]
    ring
  · rw [eq_sub_iff_add_eq, eq_div_iff hj, hb]
    ring

theorem common_iff (μ : ℝ) (hz : z = 8*A/5) (hb : b = J*(A+B) + C*A)
    (hj : J ≠ 0) :
    z = 8*μ/5 ∧ b = (2*J+C)*μ ↔ A = μ ∧ B = μ := by
  constructor
  · rintro ⟨zμ, bμ⟩
    obtain ⟨ha, ha'⟩ := gains hz hb hj
    have same : A = μ := by rw [ha, zμ]; ring
    refine ⟨same, ?_⟩
    rw [ha', same, bμ, sub_eq_iff_eq_add, div_eq_iff hj]
    ring
  · rintro ⟨ha, hb'⟩
    rw [hz, hb, ha, hb']
    exact ⟨rfl, by ring⟩

/-- The geodesic release formula is an independent input. -/
theorem release {μ : ℝ} {D : ℝ → ℝ}
    (hz : z = 8*A/5) (hb : b = J*(A+B) + C*A) (hj : J ≠ 0)
    (readings : z = 8*μ/5 ∧ b = (2*J+C)*μ)
    (model : ∀ r, D r = A + 2*(B-A)*r^2) (r : ℝ) : D r = μ := by
  obtain ⟨ha, hb'⟩ := (common_iff μ hz hb hj).mp readings
  rw [model r, ha, hb']
  ring

assert_no_sorry rate
assert_no_sorry average
assert_no_sorry crossed
assert_no_sorry gains
assert_no_sorry common_iff
assert_no_sorry release

end ReciprocalSeam.CrossedTags
