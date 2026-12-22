import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Logic.Relation
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# Identifying positive rates from local products

Each home reports the product of pᵢ pⱼ over its neighbours. Identifying
this number with the measured directional determinant ratio is an input.
The proof addresses uniqueness on an exact reciprocal contact graph.
It does not infer the graph, a determinant calibration or a proper time.
-/

namespace OPH.Duet.Volume

noncomputable section

variable {V : Type*} (N : V → Finset V)

/-- The signless Laplacian acts on log rates. -/
def signless (x : V → ℝ) (i : V) : ℝ := ∑ j ∈ N i, (x i + x j)

theorem three (x : V → ℝ) (i : V) (deg : (N i).card = 3) :
    signless N x i = 3 * x i + ∑ j ∈ N i, x j := by
  simp [signless, Finset.sum_add_distrib, deg, nsmul_eq_mul]

/-- The multiplicative observation must hold in a common calibration. -/
def ratio (p : V → ℝ) (i : V) : ℝ := ∏ j ∈ N i, p i * p j

theorem log_ratio (p : V → ℝ) (pos : ∀ i, 0 < p i) (i : V) :
    Real.log (ratio N p i) = signless N (fun j => Real.log (p j)) i := by
  unfold ratio signless
  rw [Real.log_prod (fun j _ => (mul_pos (pos i) (pos j)).ne')]
  exact Finset.sum_congr rfl (fun j _ => Real.log_mul (pos i).ne' (pos j).ne')

/-- On a closed five-step walk, alternating signs force zero at the start. -/
theorem anchor {a b c d e : V} (x : V → ℝ)
    (neg : ∀ i j, j ∈ N i → x i + x j = 0)
    (ab : b ∈ N a) (bc : c ∈ N b) (cd : d ∈ N c) (de : e ∈ N d) (ea : a ∈ N e) :
    x a = 0 := by
  linarith only [neg a b ab, neg b c bc, neg c d cd, neg d e de, neg e a ea]

theorem propagate {a i : V} (x : V → ℝ)
    (neg : ∀ i j, j ∈ N i → x i + x j = 0) (start : x a = 0)
    (walk : Relation.ReflTransGen (fun u v => v ∈ N u) a i) : x i = 0 := by
  induction walk with
  | refl => exact start
  | tail _ edge ih =>
    have h := neg _ _ edge
    rwa [ih, zero_add] at h

/-- If the individual edge products are also known, the same cycle
gives the squared rate at a directly after clearing the denominators. -/
theorem product_cycle (a b c d e : ℝ) :
    (a*b) * (c*d) * (e*a) = a^2 * (b*c) * (d*e) := by ring

variable [Fintype V]

theorem reverse_sum (sym : ∀ i j, j ∈ N i ↔ i ∈ N j) (f : V → V → ℝ) :
    (∑ i, ∑ j ∈ N i, f i j) = ∑ i, ∑ j ∈ N i, f j i := by
  classical
  have expand (g : V → V → ℝ) :
      (∑ i, ∑ j ∈ N i, g i j) =
      ∑ i, ∑ j, if j ∈ N i then g i j else 0 := by
    refine Finset.sum_congr rfl ?_
    intro i _
    rw [← Finset.sum_filter]
    simp
  rw [expand, expand, Finset.sum_comm]
  refine Finset.sum_congr rfl ?_
  intro i _
  refine Finset.sum_congr rfl ?_
  intro j _
  simp only [sym j i]

/-- Contacts occur in both directions. The factor two accounts for
the two copies of each squared sum. -/
theorem quadratic (sym : ∀ i j, j ∈ N i ↔ i ∈ N j) (x : V → ℝ) :
    (∑ i, ∑ j ∈ N i, (x i + x j)^2) = 2 * ∑ i, x i * signless N x i := by
  have same := reverse_sum N sym (fun i j => x i * (x i + x j))
  have split (i j : V) :
      (x i + x j)^2 = x i * (x i + x j) + x j * (x j + x i) := by ring
  simp_rw [split, Finset.sum_add_distrib]
  rw [← same, ← two_mul]
  simp only [signless, Finset.mul_sum]

theorem endpoints (sym : ∀ i j, j ∈ N i ↔ i ∈ N j) (x : V → ℝ)
    (ker : ∀ i, signless N x i = 0) :
    ∀ i j, j ∈ N i → x i + x j = 0 := by
  have h := quadratic N sym x
  simp only [ker, mul_zero, Finset.sum_const_zero] at h
  intro i j hj
  have hi := (Finset.sum_eq_zero_iff_of_nonneg
    (fun _ _ => Finset.sum_nonneg (fun _ _ => sq_nonneg _))).mp h i (Finset.mem_univ i)
  have he := (Finset.sum_eq_zero_iff_of_nonneg
    (fun _ _ => sq_nonneg _)).mp hi j hj
  exact sq_eq_zero_iff.mp he

/-- A pentagon fixes the logarithmic offset, and paths from its anchor
propagate it to every home. No normalization of one chosen rate is needed. -/
theorem identify {a b c d e : V} (sym : ∀ i j, j ∈ N i ↔ i ∈ N j)
    (ab : b ∈ N a) (bc : c ∈ N b) (cd : d ∈ N c) (de : e ∈ N d) (ea : a ∈ N e)
    (connected : ∀ i, Relation.ReflTransGen (fun u v => v ∈ N u) a i)
    (p q : V → ℝ) (hp : ∀ i, 0 < p i) (hq : ∀ i, 0 < q i)
    (same : ∀ i, ratio N p i = ratio N q i) : p = q := by
  let x (i : V) := Real.log (p i) - Real.log (q i)
  have ker (i : V) : signless N x i = 0 := by
    have h := congrArg Real.log (same i)
    rw [log_ratio N p hp, log_ratio N q hq] at h
    have split (j : V) : x i + x j =
        (Real.log (p i) + Real.log (p j)) - (Real.log (q i) + Real.log (q j)) := by
      unfold x
      ring
    unfold signless at *
    simp_rw [split, Finset.sum_sub_distrib]
    exact sub_eq_zero.mpr h
  have neg := endpoints N sym x ker
  have start := anchor N x neg ab bc cd de ea
  funext i
  have hi := propagate N x neg start (connected i)
  exact Real.log_injOn_pos (hp i) (hq i) (sub_eq_zero.mp hi)

assert_no_sorry three
assert_no_sorry log_ratio
assert_no_sorry anchor
assert_no_sorry propagate
assert_no_sorry product_cycle
assert_no_sorry reverse_sum
assert_no_sorry quadratic
assert_no_sorry endpoints
assert_no_sorry identify

end
end OPH.Duet.Volume
