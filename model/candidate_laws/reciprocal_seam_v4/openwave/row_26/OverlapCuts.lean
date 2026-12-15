import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-! Four cuts of a uniform triple. The uniform entropy equality and
the isolated variation at the union are separate inputs. No spatial
interpretation of the measured registers is inferred here.
From Lean/ run lake env lean -DwarningAsError=true
  ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/OverlapCuts.lean -/

namespace ReciprocalSeam.OverlapCuts

inductive Cut where
  | X | Y | I | U

open Cut

/-- X = 12, Y = 23, I = 2 and U = 123. -/
noncomputable def D (V : Cut → ℝ) : ℝ := V X + V Y - V I - V U

/-- At the uniform reference, an additive nuisance makes no contribution. -/
theorem combine {S Z K A : Cut → ℝ} {a b : ℝ}
    (uniform : D (fun i => S i + Z i) = 0) (additive : D K = 0)
    (rule : ∀ i, A i = a*S i + b*Z i + K i) :
    D A = (b-a)*D Z := by
  unfold D at uniform additive ⊢
  rw [rule X, rule Y, rule I, rule U]
  linear_combination a * uniform + additive

/-- dS, dZ, dK are union slopes under one variation, with fixed a and b.
Stationarity makes the entire cut contrast inherit the edge sign. -/
theorem inherit_gap {S Z K A : Cut → ℝ} {a b η dS dZ dK : ℝ}
    (uniform : D (fun i => S i + Z i) = 0) (additive : D K = 0)
    (rule : ∀ i, A i = a*S i + b*Z i + K i)
    (changed : dS ≠ 0) (cancel : dZ = -dS) (fixed : dK = 0)
    (stationary : η*(a*dS + b*dZ + dK) + dS = 0) :
    η * D A = D Z := by
  rw [cancel, fixed] at stationary
  have h : (η*(b-a) - 1)*dS = 0 := by linear_combination -stationary
  have gain := sub_eq_zero.mp ((mul_eq_zero.mp h).resolve_right changed)
  rw [combine uniform additive rule, ← mul_assoc, gain, one_mul]

theorem obstruction {S Z K A : Cut → ℝ} {a b η dS dZ dK : ℝ}
    (uniform : D (fun i => S i + Z i) = 0) (additive : D K = 0)
    (rule : ∀ i, A i = a*S i + b*Z i + K i)
    (changed : dS ≠ 0) (cancel : dZ = -dS) (fixed : dK = 0)
    (negative : D Z < 0) (submodular : 0 ≤ D A) (positive : 0 < η) :
    η*(a*dS + b*dZ + dK) + dS ≠ 0 := by
  intro stationary
  have h := inherit_gap uniform additive rule changed cancel fixed stationary
  exact (not_lt_of_ge (h ▸ mul_nonneg positive.le submodular)) negative

/-- Each endpoint supplies its two bits of membership in X and Y. -/
noncomputable def crossing (x y u v : Bool) : Cut → ℝ
  | X => if x = u then 0 else 1
  | Y => if y = v then 0 else 1
  | I => if (x && y) = (u && v) then 0 else 1
  | U => if (x || y) = (u || v) then 0 else 1

theorem one_edge (x y u v : Bool) : 0 ≤ D (crossing x y u v) := by
  cases x <;> cases y <;> cases u <;> cases v <;> norm_num [D, crossing]

theorem weighted {α : Type*} (s : Finset α) (x y u v : α → Bool)
    (w : α → ℝ) (hw : ∀ i ∈ s, 0 ≤ w i) :
    0 ≤ D (fun j => ∑ i ∈ s, w i * crossing (x i) (y i) (u i) (v i) j) := by
  unfold D
  rw [← Finset.sum_add_distrib, ← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib]
  apply Finset.sum_nonneg
  intro i hi
  rw [← mul_add, ← mul_sub, ← mul_sub]
  exact mul_nonneg (hw i hi) (one_edge _ _ _ _)

assert_no_sorry combine
assert_no_sorry inherit_gap
assert_no_sorry obstruction
assert_no_sorry one_edge
assert_no_sorry weighted

end ReciprocalSeam.OverlapCuts
