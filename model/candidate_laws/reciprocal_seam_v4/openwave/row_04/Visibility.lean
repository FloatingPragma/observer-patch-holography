import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Nat.Find
import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Two coherence readings per contact, each on a separate terminal trial.
Use the bisector coordinates of consensus/Window.lean. The pure two-site
geometry, relation of T to the gate, and calibration of the readings are
hypotheses. The bound allows a pair to carry zero marker probability.
-/

namespace ReciprocalSeam.Visibility

/-- p is the marker probability on the two endpoints together.
The population axes are (c,s,0) and (c,-s,0). -/
structure Contact (T p j k : ℝ) where
  c : ℝ
  s : ℝ
  u : ℝ
  v : ℝ
  w : ℝ
  stay : c^2 = 1 - T
  move : s^2 = T
  pure_pair : p^2 = u^2 + v^2 + w^2
  input : 4*j^2 + (c*u + s*v)^2 = p^2
  output : 4*k^2 + (c*u - s*v)^2 = p^2
  input_nonneg : 0 ≤ j
  output_nonneg : 0 ≤ k

/-- A planar triangle inequality from the exact Gram remainder. -/
private theorem planar {a b d j k : ℝ} (hj : 0 ≤ j) (hk : 0 ≤ k)
    (input : 4*j^2 = (a-b)^2+d^2) (output : 4*k^2 = (a+b)^2+d^2) :
    a^2 + d^2 ≤ (j+k)^2 := by
  have gram : (4*j*k)^2 = (a^2-b^2+d^2)^2 + (2*b*d)^2 := by
    calc
      _ = (4*j^2)*(4*k^2) := by ring
      _ = _ := by rw [input, output]; ring
  have h : a^2-b^2+d^2 ≤ 4*j*k :=
    le_of_sq_le_sq (by rw [gram]; exact le_add_of_nonneg_right (sq_nonneg _))
      (mul_nonneg (mul_nonneg (by norm_num) hj) hk)
  linarith only [input, output, h]

/-- All transfer probabilities, including zero and one. -/
theorem pair {T p j k : ℝ} (h : Contact T p j k) :
    Real.sqrt (T*(1-T)) * p ≤ j+k := by
  have norm : h.c^2 + h.s^2 = 1 := by rw [h.move, h.stay]; ring
  have x := congrArg (fun t : ℝ => t * h.u^2) norm
  have y := congrArg (fun t : ℝ => t * h.v^2) norm
  have left : 4*j^2 = (h.s*h.u-h.c*h.v)^2 + h.w^2 := by
    linarith only [h.pure_pair, h.input, x, y]
  have right : 4*k^2 = (h.s*h.u+h.c*h.v)^2 + h.w^2 := by
    linarith only [h.pure_pair, h.output, x, y]
  have a := planar h.input_nonneg h.output_nonneg left right
  have b := planar (a := h.c*h.v) (b := h.s*h.u) (d := h.w)
    h.input_nonneg h.output_nonneg (by rw [left]; ring) (by rw [right]; ring)
  have bound : h.s^2 * h.c^2 ≤ 1 := by
    nlinarith [sq_nonneg (h.s^2 - h.c^2)]
  have coeff : T*(1-T) = h.s^2 * h.c^2 := by rw [h.move, h.stay]
  have tt : 0 ≤ T*(1-T) := by
    rw [coeff]
    exact mul_nonneg (sq_nonneg _) (sq_nonneg _)
  apply le_of_sq_le_sq _ (add_nonneg h.input_nonneg h.output_nonneg)
  rw [mul_pow, Real.sq_sqrt tt, coeff, h.pure_pair]
  calc
    _ ≤ h.c^2 * ((h.s*h.u)^2+h.w^2) + h.s^2 * ((h.c*h.v)^2+h.w^2) := by
        linarith only [mul_le_mul_of_nonneg_right bound (sq_nonneg h.w),
          congrArg (fun t : ℝ => t*h.w^2) norm]
    _ ≤ h.c^2 * (j+k)^2 + h.s^2 * (j+k)^2 :=
        add_le_add (mul_le_mul_of_nonneg_left a (sq_nonneg _))
          (mul_le_mul_of_nonneg_left b (sq_nonneg _))
    _ = _ := by rw [← add_mul, norm, one_mul]

/-- At balanced transfer it suffices to check the weaker square bound. -/
theorem balanced {p j k : ℝ} (hj : 0 ≤ j) (hk : 0 ≤ k)
    (h : p^2 ≤ 4*j^2 + 4*k^2) : p/2 ≤ j+k := by
  apply le_of_sq_le_sq _ (add_nonneg hj hk)
  nlinarith [mul_nonneg hj hk]

open scoped Classical

variable {H : Type*} [Fintype H]

/-- Index the contacts in chronological order, breaking ties within
a disjoint layer arbitrarily. The support of each visit is supplied. -/
noncomputable def weight (touch : ℕ → H → Prop) (p : ℕ → H → ℝ) (t : ℕ) : ℝ :=
  ∑ i, if touch t i then p t i else 0

/-- Each initial holder probability contributes to its first visit.
Subsequent visits may redistribute the marker arbitrarily. -/
theorem cover {n : ℕ} {touch : ℕ → H → Prop} {p : ℕ → H → ℝ}
    (initial : ∑ i, p 0 i = 1)
    (positive : ∀ t < n, ∀ i, 0 ≤ p t i)
    (fixed : ∀ t < n, ∀ i, ¬ touch t i → p (t+1) i = p t i)
    (visits : ∀ i, ∃ t < n, touch t i) :
    1 ≤ ∑ t ∈ Finset.range n, weight touch p t := by
  unfold weight
  rw [← initial, Finset.sum_comm]
  apply Finset.sum_le_sum
  intro i _
  let a := Nat.find (visits i)
  have first : a < n ∧ touch a i := Nat.find_spec (visits i)
  have unchanged (t : ℕ) (ht : t ≤ a) : p t i = p 0 i := by
    induction t with
    | zero => rfl
    | succ t ih =>
      have lt : t < a := ht
      have htn := lt.trans first.1
      have idle : ¬ touch t i := fun he => Nat.find_min (visits i) lt ⟨htn, he⟩
      exact (fixed t htn i idle).trans (ih lt.le)
  calc
    p 0 i = (if touch a i then p a i else 0) := by
      rw [if_pos first.2, unchanged a le_rfl]
    _ ≤ _ := Finset.single_le_sum
      (f := fun t => if touch t i then p t i else 0)
      (fun t ht => by
        dsimp only
        split
        · exact positive t (Finset.mem_range.mp ht) i
        · exact le_rfl)
      (Finset.mem_range.mpr first.1)

/-- Sum the two separately read contrasts over one complete sweep. -/
theorem sweep {n : ℕ} {touch : ℕ → H → Prop} {p : ℕ → H → ℝ}
    {T : ℝ} {j k : ℕ → ℝ}
    (initial : ∑ i, p 0 i = 1)
    (positive : ∀ t < n, ∀ i, 0 ≤ p t i)
    (fixed : ∀ t < n, ∀ i, ¬ touch t i → p (t+1) i = p t i)
    (visits : ∀ i, ∃ t < n, touch t i)
    (local_readings : ∀ t < n, Contact T (weight touch p t) (j t) (k t)) :
    Real.sqrt (T*(1-T)) ≤ ∑ t ∈ Finset.range n, (j t + k t) := by
  calc
    _ = Real.sqrt (T*(1-T)) * 1 := (mul_one _).symm
    _ ≤ Real.sqrt (T*(1-T)) * ∑ t ∈ Finset.range n, weight touch p t :=
      mul_le_mul_of_nonneg_left (cover initial positive fixed visits) (Real.sqrt_nonneg _)
    _ = _ := Finset.mul_sum _ _ _
    _ ≤ _ := Finset.sum_le_sum fun t ht => pair (local_readings t (Finset.mem_range.mp ht))

assert_no_sorry balanced
assert_no_sorry sweep

end ReciprocalSeam.Visibility
