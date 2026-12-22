import ObserverPatchHolography.EinsteinBranch.SourceWeighing

set_option autoImplicit false

/-!
# Differential traction and the pressure integral on a finite cut

`F i j a` is the change in component `a` of the total force on `i` from
`j`, including supports, in one common frame. Sum over *all* pairs. A
shared face may exchange force between any two of its members. Absent
interactions contribute zero. The displacement field `x` is fixed across
arms. Neither a metric nor a central pair force is assumed.

This is the finite force-balance step behind “Clocks outside any source”
in the observer-spacetime paper. Interpreting this moment as the pressure
term of eq:newton, imposing stationary total balance, and identifying the
complete force from fresh crossing reports are physical hypotheses.
-/

namespace OPH.EinsteinBranch.Rim

open scoped BigOperators

noncomputable section

variable {Home : Type*} (D : Finset Home) (x : Home → Fin 3 → ℝ)
    (F : Home → Home → Fin 3 → ℝ)

/-- Internal moment. Each unordered pair is counted twice. -/
def traceMoment : ℝ :=
  ∑ a, (∑ i ∈ D, ∑ j ∈ D, (x j a - x i a) * F i j a) / 2

variable [Fintype Home] [DecidableEq Home]

def rim : ℝ := ∑ a, ∑ i ∈ D, x i a * ∑ j ∈ Dᶜ, F i j a

def bulk : ℝ := ∑ a, ∑ i ∈ D, x i a * ∑ j, F i j a

/-- Pair reciprocity turns the internal trace into the difference of
the boundary traction moment and the total force moment. -/
theorem virial (opposite : ∀ i ∈ D, ∀ j ∈ D, ∀ a, F i j a = -F j i a) :
    traceMoment D x F = rim D x F - bulk D x F := by
  unfold traceMoment rim bulk
  rw [← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl ?_
  intro a _
  have flip : (∑ i ∈ D, ∑ j ∈ D, x j a * F i j a) =
      -(∑ i ∈ D, ∑ j ∈ D, x i a * F i j a) := by
    rw [Finset.sum_comm]
    simp only [← Finset.sum_neg_distrib]
    refine Finset.sum_congr rfl ?_
    intro i hi
    refine Finset.sum_congr rfl ?_
    intro j hj
    rw [opposite j hj i hi a, mul_neg]
  have split : (∑ i ∈ D, x i a * ∑ j, F i j a) =
      (∑ i ∈ D, ∑ j ∈ D, x i a * F i j a) +
      (∑ i ∈ D, x i a * ∑ j ∈ Dᶜ, F i j a) := by
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl ?_
    intro i _
    rw [← Finset.mul_sum, ← mul_add, Finset.sum_add_sum_compl D (fun j => F i j a)]
  simp only [sub_mul, Finset.sum_sub_distrib, flip, split]
  ring

omit [Fintype Home] [DecidableEq Home] in
/-- Matching reports have force content only for the specified common
reader. Reports may include every face crossing this particular pair.
Interior force changes need not be readable by this apparatus. -/
theorem zero_crossing {Report : Type*} (left right : Home → Home → Report)
    (read : Home → Home → Report → Fin 3 → ℝ)
    (matched : ∀ i ∈ D, ∀ j ∉ D, left i j = right i j)
    (locality : ∀ i ∈ D, ∀ j ∉ D, F i j = read i j (left i j) - read i j (right i j)) :
    ∀ i ∈ D, ∀ j ∉ D, F i j = 0 := by
  intro i hi j hj
  rw [locality i hi j hj, matched i hi j hj, sub_self]

variable (opposite : ∀ i ∈ D, ∀ j ∈ D, ∀ a, F i j a = -F j i a)
    (balance : ∀ i ∈ D, ∀ a, (∑ j, F i j a) = 0)
    (crossing : ∀ i ∈ D, ∀ j ∉ D, F i j = 0)

include opposite balance crossing in
/-- Vanishing integrated trace allows nonzero internal forces. -/
theorem confined :
    rim D x F = 0 ∧ bulk D x F = 0 ∧ traceMoment D x F = 0 := by
  have hr : rim D x F = 0 := by
    unfold rim
    refine Finset.sum_eq_zero fun a _ => Finset.sum_eq_zero fun i hi => ?_
    have h : (∑ j ∈ Dᶜ, F i j a) = 0 := by
      refine Finset.sum_eq_zero fun j hj => ?_
      rw [crossing i hi j (Finset.mem_compl.mp hj)]
      rfl
    rw [h, mul_zero]
  have hb : bulk D x F = 0 := by
    unfold bulk
    refine Finset.sum_eq_zero fun a _ => Finset.sum_eq_zero fun i hi => ?_
    rw [balance i hi a, mul_zero]
  exact ⟨hr, hb, by rw [virial D x F opposite, hr, hb, sub_zero]⟩

include opposite balance crossing in
/-- Once the trace is identified with pressure, a unit of extra work
and zero clock flux require a full unit of compensation from uncovered
energy and field residual alone. -/
theorem one_unit (κ mass uncovered pressure residual flux : ℝ)
    (hk : κ ≠ 0) (quiet : flux = 0) (clock : flux = κ * mass / 2)
    (stress : pressure = traceMoment D x F)
    (poisson : flux = κ * ((1 + uncovered) + pressure) / 2 + κ * residual / 2) :
    pressure = 0 ∧ mass = 0 ∧ uncovered + residual = -1 := by
  obtain ⟨hr, hb, ht⟩ := confined D x F opposite balance crossing
  have b := SourceWeighing.source_budget mass 1 uncovered pressure (rim D x F)
    (bulk D x F) residual flux κ hk clock (stress.trans (virial D x F opposite)) poisson
  have h : κ * mass = 0 := by linarith
  have zero := (mul_eq_zero.mp h).resolve_left hk
  exact ⟨stress.trans ht, zero, by linarith⟩

assert_no_sorry virial
assert_no_sorry zero_crossing
assert_no_sorry confined
assert_no_sorry one_unit

end
end OPH.EinsteinBranch.Rim
