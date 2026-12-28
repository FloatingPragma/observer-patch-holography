import InformationProjection.GlobalObjective
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Ring

namespace OPH.WorkEquilibrium

open OPH.Thermodynamics

variable {Ω : Type*} [Fintype Ω]

noncomputable def mean (p f : Ω → ℝ) : ℝ := ∑ i, p i * f i
noncomputable def entropy (p : Ω → ℝ) : ℝ := -mean p (fun i => Real.log (p i))

/-- Shared expectations of the readout functions imply shared expectations
of every affine combination of them. This includes empty cells of p. -/
theorem same_log_mean (p r x y w : Ω → ℝ) (a b c d : ℝ)
    (logForm : ∀ i, Real.log (r i) = a + b * x i + c * y i + d * w i)
    (mass : ∑ i, p i = ∑ i, r i) (mx : mean p x = mean r x)
    (my : mean p y = mean r y) (mw : mean p w = mean r w) :
    mean p (fun i => Real.log (r i)) = mean r (fun i => Real.log (r i)) := by
  have expand (s : Ω → ℝ) :
      mean s (fun i => Real.log (r i)) =
        a*(∑ i, s i) + b*mean s x + c*mean s y + d*mean s w := by
    unfold mean
    simp only [Finset.mul_sum, ← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl
    intro i _
    rw [logForm]
    ring
  rw [expand, expand, mass, mx, my, mw]

/-- At fixed measured sufficient statistics, the entropy deficit is exactly
relative entropy. The strict finite Gibbs inequality gives uniqueness. -/
theorem entropy_deficit (p r : Ω → ℝ) (hr : ∀ i, 0 < r i)
    (cross : mean p (fun i => Real.log (r i)) = mean r (fun i => Real.log (r i))) :
    entropy r - entropy p = kl p r := by
  unfold entropy
  rw [← cross]
  unfold mean kl
  rw [show -(∑ i, p i * Real.log (r i)) - -(∑ i, p i * Real.log (p i)) =
    (∑ i, p i * Real.log (p i)) - ∑ i, p i * Real.log (r i) by ring,
    ← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro i _
  by_cases h : p i = 0
  · simp [h]
  · rw [klTerm_of_pos h, Real.log_div h (hr i).ne']
    ring

theorem unique_maximum (p r : Ω → ℝ) (hp : ∀ i, 0 ≤ p i) (hr : ∀ i, 0 < r i)
    (mass : ∑ i, p i = ∑ i, r i)
    (cross : mean p (fun i => Real.log (r i)) = mean r (fun i => Real.log (r i)))
    (different : p ≠ r) : entropy p < entropy r := by
  have h := InformationProjection.kl_pos_of_ne p r hp (fun i => (hr i).le)
    (fun i hi => False.elim ((hr i).ne' hi)) mass different
  linarith only [entropy_deficit p r hr cross, h]

/-- The product count marginal is 1/4 on each outer cell and 1/2 on
the middle cell. This log-affine representation covers all nine cells. -/
theorem count_log_form (q : ℝ) (hq : 0 < q) (hl : q < 1)
    (x y : Bool) :
    let rx : ℝ := if x then 1/2 else 1/4
    let ry : ℝ := if y then 1/2 else 1/4
    let w : Bool := x == y
    let r := rx*ry*(if w then 2*q else 2*(1-q))
    Real.log r = Real.log (1/4:ℝ) + Real.log (1/4:ℝ) + Real.log (2*(1-q)) +
      (Real.log (1/2:ℝ)-Real.log (1/4:ℝ))*(if x then 1 else 0) +
      (Real.log (1/2:ℝ)-Real.log (1/4:ℝ))*(if y then 1 else 0) +
      (Real.log (2*q)-Real.log (2*(1-q)))*(if w then 1 else 0) := by
  dsimp
  have hq' : 2*q ≠ 0 := ne_of_gt (by positivity)
  have hc : 2*(1-q) ≠ 0 := ne_of_gt (by linarith)
  cases x <;> cases y <;>
    simp only [show (false == false) = true from rfl, show (true == true) = true from rfl,
      show (false == true) = false from rfl, show (true == false) = false from rfl, Bool.false_eq_true, if_false, if_true] <;>
    rw [Real.log_mul (mul_ne_zero (by norm_num) (by norm_num)) (by assumption),
        Real.log_mul (by norm_num) (by norm_num)] <;> ring

end OPH.WorkEquilibrium
