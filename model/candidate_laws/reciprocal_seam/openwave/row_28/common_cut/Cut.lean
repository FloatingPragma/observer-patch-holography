import Mathlib.Data.Real.Basic
import Mathlib.LinearAlgebra.Dimension.Constructions
import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

/-!
A six-station cut on a unit three-sphere. Only inner products and
dimension enter. No radius, distance assignment or ambient spacetime
is inferred from the circuit readings in this file.
-/
namespace ReciprocalSeam.CommonCut

set_option autoImplicit false

abbrev E := Fin 4 → ℝ

noncomputable def dot (x : E) : E →ₗ[ℝ] ℝ where
  toFun y := ∑ i, x i * y i
  map_add' y z := by simp [mul_add, Finset.sum_add_distrib]
  map_smul' r y := by
    change (∑ i, x i * (r * y i)) = r * ∑ i, x i * y i
    simp only [Finset.mul_sum, mul_left_comm]

theorem comm (x y : E) : dot x y = dot y x := by
  simp [dot, mul_comm]

local notation "⟪" x "," y "⟫" => dot x y

variable {P : Fin 4 → E} {q : ℝ}

/-- Four unit stations with equal pair products. -/
def Base (P : Fin 4 → E) (q : ℝ) : Prop :=
  ∀ i j, ⟪P i, P j⟫ = (if i = j then 1 - q else 0) + q

private theorem project (h : Base P q) (v : Fin 4 → ℝ) (j : Fin 4) :
    ⟪∑ i, v i • P i, P j⟫ = v j * (1-q) + (∑ i, v i) * q := by
  unfold Base at h
  rw [comm]
  simp only [map_sum, map_smul, smul_eq_mul, h, mul_add, Finset.sum_add_distrib]
  simp [mul_ite, ← Finset.sum_mul]

private theorem sum4 (g : Fin 4 → ℝ) :
    ∑ i, g i = g 0 + (g 1 + (g 2 + g 3)) := by
  simp only [Fin.sum_univ_succ, Finset.univ_eq_empty, Finset.sum_empty, add_zero]
  rfl

theorem independent (h : Base P q) (lo : 0 ≤ q) (hi : q < 1) :
    LinearIndependent ℝ P := by
  rw [Fintype.linearIndependent_iff]
  intro v zero j
  have van (i : Fin 4) := project h v i
  simp only [zero, comm (0 : E), map_zero] at van
  have tot : (∑ i, v i) * (1 + 3*q) = 0 := by
    have a := van 0
    have b := van 1
    have c := van 2
    have d := van 3
    simp only [sum4] at a b c d ⊢
    linarith
  have sumZero := (mul_eq_zero.mp tot).resolve_right (by linarith)
  have e := van j
  rw [sumZero, zero_mul, add_zero] at e
  exact (mul_eq_zero.mp e.symm).resolve_right (by linarith)

private theorem expand (h : Base P q)
    (lo : 0 ≤ q) (hi : q < 1) (X : E) :
    ∃ v : Fin 4 → ℝ, (∀ i, ⟪X, P i⟫ = v i * (1-q) + (∑ j, v j) * q) ∧
      (∀ Y : E, ⟪X,Y⟫ = ∑ j, v j * ⟪Y,P j⟫) := by
  let b := basisOfLinearIndependentOfCardEqFinrank (independent h lo hi)
    (Module.finrank_fintype_fun_eq_card ℝ).symm
  let v : Fin 4 → ℝ := b.repr X
  have eb : ⇑b = P := coe_basisOfLinearIndependentOfCardEqFinrank _ _
  have e : ∑ i, v i • P i = X := by
    have eq := b.sum_repr X
    rw [eb] at eq
    exact eq
  refine ⟨v, ?_, ?_⟩
  · intro i
    rw [← e, project h]
  · intro Y
    rw [comm, ← e]
    simp only [map_sum, map_smul, smul_eq_mul]

/-- A unit fifth station closer to both first points cannot have
coefficients summing to one. It would lie strictly between them. -/
private theorem notAffine {x y a b c d s : ℝ}
    (hi : q < 1) (lx : q < x) (ly : q < y)
    (sum : s = a + b + c + d)
    (ax : x = a * (1-q) + s*q) (ay : y = b * (1-q) + s*q)
    (cc : q = c * (1-q) + s*q) (dd : q = d * (1-q) + s*q)
    (unit : 1 = a*x + b*y + c*q + d*q) : s ≠ 1 := by
  intro eq
  have pc : c = 0 := (mul_eq_zero.mp (show c*(1-q)=0 by rw [eq] at cc; linarith)).resolve_right
    (by linarith)
  have pd : d = 0 := (mul_eq_zero.mp (show d*(1-q)=0 by rw [eq] at dd; linarith)).resolve_right
    (by linarith)
  have ab : a+b=1 := by linarith
  rw [eq] at ax ay
  have pa : 0 < a := by
    by_contra! n
    linarith [mul_nonpos_of_nonpos_of_nonneg n (sub_pos.mpr hi).le]
  have pb : 0 < b := by
    by_contra! n
    linarith [mul_nonpos_of_nonpos_of_nonneg n (sub_pos.mpr hi).le]
  rw [pc, pd] at unit
  have bad : 2*a*b*(1-q)=0 := by
    linear_combination unit + a*ax + b*ay + ((a+b+1)*(1-q)+q)*ab
  exact (ne_of_gt (mul_pos (mul_pos (mul_pos (by norm_num) pa) pb) (sub_pos.mpr hi))) bad

private theorem upper {X A : E} (xx : ⟪X,X⟫ = 1) (aa : ⟪A,A⟫ = 1) :
    ⟪X,A⟫ ≤ 1 := by
  have pos : 0 ≤ ⟪X-A,X-A⟫ := by
    change 0 ≤ ∑ i, (X-A) i * (X-A) i
    exact Finset.sum_nonneg fun i _ => mul_self_nonneg _
  rw [map_sub, comm (X-A) X, comm (X-A) A, map_sub, map_sub, xx, aa, comm A X] at pos
  linarith

/-- X is closer to 0,1 and Y to 2,3. The remaining eleven
off-diagonal products coincide. No equality of the four short
distances is required. -/
theorem six {X Y : E} (base : Base P q) (lo : 0 ≤ q)
    (xx : ⟪X,X⟫ = 1) (yy : ⟪Y,Y⟫ = 1) (xy : ⟪X,Y⟫ = q)
    (x0 : q < ⟪X,P 0⟫) (x1 : q < ⟪X,P 1⟫)
    (x2 : ⟪X,P 2⟫ = q) (x3 : ⟪X,P 3⟫ = q)
    (y0 : ⟪Y,P 0⟫ = q) (y1 : ⟪Y,P 1⟫ = q)
    (y2 : q < ⟪Y,P 2⟫) (y3 : q < ⟪Y,P 3⟫) : q = 0 := by
  have aa : ⟪P 0,P 0⟫ = 1 := by rw [base 0 0, if_pos rfl]; ring
  have hi : q < 1 := lt_of_lt_of_le x0 (upper xx aa)
  obtain ⟨u, U, f⟩ := expand base lo hi X
  obtain ⟨v, V, g⟩ := expand base lo hi Y
  have ux := f X
  have vy := g Y
  have cross := f Y
  simp only [sum4, xx, yy, xy, x2, x3, y0, y1] at ux vy cross
  have uc := (x2.symm.trans (U 2))
  have ud := (x3.symm.trans (U 3))
  have va := (y0.symm.trans (V 0))
  have vb := (y1.symm.trans (V 1))
  have neqX := notAffine hi x0 x1
    (show ∑ i, u i = u 0 + u 1 + u 2 + u 3 by rw [sum4]; ring)
    (U 0) (U 1) uc ud (by linarith only [ux])
  have neqY := notAffine hi y2 y3
    (show ∑ i, v i = v 2 + v 3 + v 0 + v 1 by rw [sum4]; ring)
    (V 2) (V 3) va vb (by linarith only [vy])
  have same : u 2 = u 3 := by
    apply mul_right_cancel₀ (sub_pos.mpr hi).ne'
    linarith only [uc, ud]
  have prod : u 2 * (1+q-⟪Y,P 2⟫-⟪Y,P 3⟫) = 0 := by
    rw [sum4, ← same] at uc
    rw [← same] at cross
    linarith only [uc, cross]
  have nz : 1+q-⟪Y,P 2⟫-⟪Y,P 3⟫ ≠ 0 := by
    intro eq
    apply neqY
    apply mul_right_cancel₀ (show 1 + 3*q ≠ 0 by linarith)
    have vc := V 2
    have vd := V 3
    simp only [sum4] at va vb vc vd ⊢
    linarith only [va, vb, vc, vd, eq]
  have z := (mul_eq_zero.mp prod).resolve_right nz
  rw [z, zero_mul, zero_add] at uc
  by_contra hq
  apply neqX
  apply mul_right_cancel₀ hq
  rw [one_mul, ← uc]

/-- On the forced orthogonal base the two closer entries alone
recover all comparisons with X. -/
theorem line {X : E} (base : Base P 0) (x2 : ⟪X,P 2⟫ = 0) (x3 : ⟪X,P 3⟫ = 0)
    (Z : E) : ⟪X,Z⟫ = ⟪X,P 0⟫*⟪Z,P 0⟫ + ⟪X,P 1⟫*⟪Z,P 1⟫ := by
  obtain ⟨u, U, f⟩ := expand base le_rfl (by norm_num) X
  simp only [sub_zero, mul_one, mul_zero, add_zero] at U
  have e := f Z
  simp only [sum4, ← U, x2, x3, zero_mul, add_zero] at e
  exact e

/-- A seventh station with nonnegative products sees X strictly
closer precisely if it sees at least one of X's two endpoints closer. -/
theorem seventh {X Z : E} (base : Base P 0)
    (x0 : 0 < ⟪X,P 0⟫) (x1 : 0 < ⟪X,P 1⟫)
    (x2 : ⟪X,P 2⟫ = 0) (x3 : ⟪X,P 3⟫ = 0)
    (z0 : 0 ≤ ⟪Z,P 0⟫) (z1 : 0 ≤ ⟪Z,P 1⟫) :
    0 < ⟪X,Z⟫ ↔ 0 < ⟪Z,P 0⟫ ∨ 0 < ⟪Z,P 1⟫ := by
  rw [line base x2 x3]
  constructor
  · intro pos
    by_contra! hn
    linarith [mul_nonpos_of_nonneg_of_nonpos x0.le hn.1,
      mul_nonpos_of_nonneg_of_nonpos x1.le hn.2]
  · rintro (a|b)
    · exact add_pos_of_pos_of_nonneg (mul_pos x0 a) (mul_nonneg x1.le z1)
    · exact add_pos_of_nonneg_of_pos (mul_nonneg x0.le z0) (mul_pos x1 b)

assert_no_sorry independent
assert_no_sorry six
assert_no_sorry line
assert_no_sorry seventh
end ReciprocalSeam.CommonCut
