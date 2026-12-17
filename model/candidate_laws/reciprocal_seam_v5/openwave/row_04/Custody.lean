import Mathlib.Data.Complex.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! On the admitted equal-charge FA link take the registered one-visit
matrix on orders 12 and 21. The guard probability, link, contact selection
and access to the four terminal frequencies are experimental premises. -/

namespace ReciprocalSeamV5.Custody
noncomputable section
open Complex

def a : ℂ := ⟨1/2, -1/2⟩
def b : ℂ := ⟨1/2, 1/2⟩

def visit (p : ℂ × ℂ) : ℂ × ℂ :=
  (a*p.1 + b*p.2, b*p.1 + a*p.2)

def run : ℕ → ℂ × ℂ
  | 0 => (1, 0)
  | n+1 => visit (run n)

/-- The two orders exchange exactly after two visits, for any input. -/
theorem twice (p : ℂ × ℂ) : visit (visit p) = p.swap := by
  apply Prod.ext <;> apply Complex.ext <;> simp [visit, a, b, mul_re, mul_im] <;> ring

theorem shifted (n : ℕ) : run (n+2) = (run n).swap := twice _

theorem periodic (n : ℕ) : run (n+4) = run n := by
  rw [show n+4 = n+2+2 by rfl, shifted, shifted]
  rfl

theorem conserved (p : ℂ × ℂ) :
    normSq (visit p).1 + normSq (visit p).2 = normSq p.1 + normSq p.2 := by
  simp [visit, a, b, normSq_apply, mul_re, mul_im]
  ring

/-- Every matched stop retains the entire accepted probability. -/
theorem retained (n : ℕ) : normSq (run n).1 + normSq (run n).2 = 1 := by
  induction n with
  | zero => simp [run]
  | succ n ih => rw [run, conserved, ih]

theorem readings (k : ℕ) :
    normSq (run (4*k)).2 = 0 ∧ normSq (run (4*k+1)).2 = 1/2 ∧
    normSq (run (4*k+2)).2 = 1 ∧ normSq (run (4*k+3)).2 = 1/2 := by
  have base : run (4*k) = (1, 0) := by
    induction k with
    | zero => rfl
    | succ k ih => rw [Nat.mul_succ, periodic, ih]
  rw [show 4*k+3 = 4*k+1+2 by rfl, shifted, shifted,
    show run (4*k+1) = visit (run (4*k)) by rfl, base]
  norm_num [visit, a, b, normSq_apply]

/-- Probability of 21 minus probability of 12 after one more free visit. -/
def contrast (p : ℂ × ℂ) : ℝ := normSq (visit p).2 - normSq (visit p).1

theorem quadrature (p : ℂ × ℂ) : contrast p = 2 * (star p.1 * p.2).im := by
  simp [contrast, visit, a, b, normSq_apply, mul_re, mul_im]
  ring

/-- The unread order record makes the two prior histories separate. -/
theorem copied (u v : ℂ) : contrast (u, 0) + contrast (0, v) = 0 := by
  simp [quadrature]

theorem oddStop (k : ℕ) : |contrast (run (2*k+1))| = 1 := by
  induction k with
  | zero => norm_num [contrast, run, twice]
  | succ k ih =>
    rw [show 2*(k+1)+1 = (2*k+1)+2 by ring, shifted]
    have flip (p : ℂ × ℂ) : contrast p.swap = -contrast p := by
      simp [quadrature, mul_im]
      ring
    rw [flip, abs_neg, ih]

/-- A pure product has amplitudes x,u,v,y on 11,12,21,22 with xy=uv.
Their common scale may include the square root of the branch weight. -/
theorem productBound {x u v y : ℂ} (h : x*y = u*v) :
    |contrast (u,v)| ≤ normSq x + normSq y := by
  have hc : normSq (star u * v) = normSq x * normSq y := by
    rw [← map_mul, h, map_mul, map_mul]
    simp
  rw [quadrature]
  change |2 * (star u * v).im| ≤ normSq x + normSq y
  have he : (2 * (star u * v).im)^2 ≤ (normSq x + normSq y)^2 := by
    rw [normSq_apply (star u * v)] at hc
    nlinarith only [hc, sq_nonneg (star u * v).re, sq_nonneg (normSq x - normSq y)]
  have hp := add_nonneg (normSq_nonneg x) (normSq_nonneg y)
  exact (sq_le_sq₀ (abs_nonneg _) hp).mp (by rwa [sq_abs])

/-- 11 and 22 are unchanged. Summing the product branches therefore
bounds the measured contrast by the sum of the other two frequencies. -/
theorem separable {ι : Type*} [Fintype ι] (x u v y : ι → ℂ)
    (h : ∀ i, x i * y i = u i * v i) :
    |∑ i, contrast (u i, v i)| ≤ (∑ i, normSq (x i)) + ∑ i, normSq (y i) := by
  rw [← Finset.sum_add_distrib]
  exact (Finset.abs_sum_le_sum_abs _ _).trans
    (Finset.sum_le_sum fun i _ => productBound (h i))

/-- Deterministic error bound for the four unconditional frequencies. -/
theorem stability {a b c d a' b' c' d' ε : ℝ}
    (ha : |a-a'| ≤ ε) (hb : |b-b'| ≤ ε) (hc : |c-c'| ≤ ε) (hd : |d-d'| ≤ ε) :
    |a-b| - c - d ≤ |a'-b'| - c' - d' + 4*ε := by
  have hm : |a-b| ≤ ε + |a'-b'| + ε := by
    rw [show a-b = (a-a') + (a'-b') + (b'-b) by ring]
    apply (abs_add_le _ _).trans
    exact add_le_add ((abs_add_le _ _).trans (add_le_add ha le_rfl)) (by rwa [abs_sub_comm])
  linarith only [hm, (abs_le.mp hc).1, (abs_le.mp hd).1]

assert_no_sorry stability
assert_no_sorry twice
assert_no_sorry shifted
assert_no_sorry periodic
assert_no_sorry conserved
assert_no_sorry retained
assert_no_sorry readings
assert_no_sorry quadrature
assert_no_sorry copied
assert_no_sorry oddStop
assert_no_sorry productBound
assert_no_sorry separable

end
end ReciprocalSeamV5.Custody
