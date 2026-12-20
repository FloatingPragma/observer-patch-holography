import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
One full step under the staggered energy convention of Loom ACTION.md.
The impulse J includes its generator. B and B' are the oriented loop
gradients before and after the step. The regional test requires the
same edge and ring fluxes on both sides. R is the integration defect
to check against measured or independently predicted ring changes.
The calculation supplies neither a vanishing defect nor a material
store paying for the impulse.
-/

namespace Thread.Flow

open scoped InnerProductSpace
noncomputable section

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

def kinetic (E : V) := ‖E‖ ^ 2 / 2
def stagger (h : ℝ) (E B : V) := -h / 2 * ⟪E, B⟫_ℝ
def work (E E' J : V) := ⟪(1/2 : ℝ) • (E + E'), J⟫_ℝ
def flux (h : ℝ) (E' B B' : V) := h / 2 * ⟪E', B + B'⟫_ℝ

/-- Positive flux leaves the edge for the rings. -/
theorem edge (h : ℝ) (E E' J B B' : V) (step : E' = E + J - h • B) :
    (kinetic E' + stagger h E' B') - (kinetic E + stagger h E B) =
      work E E' J - flux h E' B B' := by
  have impulse : J = E' + h • B - E := by
    rw [step, sub_add_cancel, add_sub_cancel_left]
  rw [impulse]
  simp only [kinetic, stagger, work, flux, real_inner_smul_left, inner_sub_right,
    inner_add_right, inner_add_left, real_inner_smul_right, real_inner_self_eq_norm_sq]
  rw [real_inner_comm E E']
  ring

variable {A D : Type*} [Fintype A] [Fintype D]

/-- Split a single edge's gradient into its incident ring contributions.
Use zero contributions for nonincident rings. -/
theorem splitEdge (h : ℝ) (E E' J : V) (B B' : A → V)
    (step : E' = E + J - h • (∑ a, B a)) :
    (kinetic E' + stagger h E' (∑ a, B' a)) - (kinetic E + stagger h E (∑ a, B a)) =
      work E E' J - ∑ a, flux h E' (B a) (B' a) := by
  rw [edge h E E' J _ _ step]
  unfold flux
  rw [← Finset.sum_add_distrib, inner_sum, Finset.mul_sum]

/-- With edge and ring indicators i and j, internal incidences have
coefficient zero. Boundary incidences have opposite signs according
to which end is selected. Any real weights are allowed. -/
theorem region (dH W : D → ℝ) (dV R : A → ℝ) (F : A → D → ℝ)
    (i : D → ℝ) (j : A → ℝ)
    (edges : ∀ e, dH e = W e - ∑ a, F a e)
    (rings : ∀ a, dV a = (∑ e, F a e) + R a) :
    (∑ e, i e * dH e) + (∑ a, j a * dV a) =
      (∑ e, i e * W e) + (∑ a, j a * R a) + ∑ a, ∑ e, (j a - i e) * F a e := by
  have swap : (∑ e, ∑ a, i e * F a e) = ∑ a, ∑ e, i e * F a e :=
    Finset.sum_comm
  simp only [edges, rings, mul_sub, mul_add, sub_mul, Finset.mul_sum,
    Finset.sum_sub_distrib, Finset.sum_add_distrib]
  rw [swap]
  ring

theorem whole (dH W : D → ℝ) (dV R : A → ℝ) (F : A → D → ℝ)
    (edges : ∀ e, dH e = W e - ∑ a, F a e)
    (rings : ∀ a, dV a = (∑ e, F a e) + R a) :
    (∑ e, dH e) + (∑ a, dV a) = (∑ e, W e) + ∑ a, R a := by
  simpa using region dH W dV R F (fun _ => 1) (fun _ => 1) edges rings

assert_no_sorry edge
assert_no_sorry splitEdge
assert_no_sorry region
assert_no_sorry whole

end
end Thread.Flow
