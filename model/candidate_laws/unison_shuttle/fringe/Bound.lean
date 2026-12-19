import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Return measurements and kinetic energy. The spectral representation,
drift calibration, apparatus and optical hypotheses are external inputs. -/

namespace Shuttle.Fringe
open Real

/-- x contains the real phases of a block after subtracting the block mean.
A is the absolute value of its unnormalized trace. -/
theorem floorBlock {d : ℕ} (x : Fin d → ℝ) (p A h K : ℝ)
    (size : 0 < (d : ℝ)) (step : 0 < h) (amp : 0 ≤ A)
    (trace : A^2 = (∑ i, cos (x i))^2 + (∑ i, sin (x i))^2)
    (miss : (d : ℝ)^2 * p = (d : ℝ)^2 - A^2)
    (energy : 10*h^2*K = ∑ i, (x i)^2) :
    (d : ℝ)*p / (10*h^2) ≤ 2*(d-A)/(10*h^2) ∧
    2*(d-A)/(10*h^2) ≤ K := by
  have denom : 0 < 10*h^2 := by positivity
  constructor
  · apply (div_le_div_iff_of_pos_right denom).mpr
    apply (mul_le_mul_iff_right₀ size).mp
    linarith [sq_nonneg ((d : ℝ)-A)]
  · have ge : (∑ i, cos (x i)) ≤ A := by
      by_contra! bad
      nlinarith [sq_nonneg (∑ i, sin (x i))]
    have compare (i : Fin d) : 2 - 2*cos (x i) ≤ (x i)^2 := by
      linarith [one_sub_sq_div_two_le_cos (x := x i)]
    have hsum := Finset.sum_le_sum (s := Finset.univ) fun i _ => compare i
    rw [Finset.sum_sub_distrib, ← Finset.mul_sum] at hsum
    simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul] at hsum
    apply (div_le_iff₀ denom).mpr
    linarith

/-- The upper bound requires every pairwise phase difference in the
given lift to be at most π in magnitude. -/
theorem upperBlock {d : ℕ} (x : Fin d → ℝ) (p h K : ℝ)
    (size : 0 < (d : ℝ)) (step : 0 < h)
    (centered : ∑ i, x i = 0)
    (spread : ∀ i j, |x i-x j| ≤ π)
    (miss : (d : ℝ)^2*p = (d : ℝ)^2 - ((∑ i, cos (x i))^2 + (∑ i, sin (x i))^2))
    (energy : 10*h^2*K = ∑ i, (x i)^2) :
    K ≤ (π^2/4) * ((d : ℝ)*p / (10*h^2)) := by
  have pair (i j : Fin d) : (2/π^2)*(x i-x j)^2 ≤ 1-cos (x i-x j) := by
    linarith [cos_le_one_sub_mul_cos_sq (spread i j)]
  have sums := Finset.sum_le_sum (s := Finset.univ) fun i _ =>
    Finset.sum_le_sum (s := Finset.univ) fun j _ => pair i j
  have variance : (∑ i, ∑ j, (x i-x j)^2) = 2*d*∑ i, (x i)^2 := by
    simp_rw [sub_sq, Finset.sum_add_distrib, Finset.sum_sub_distrib]
    simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul,
      ← Finset.mul_sum, centered, mul_zero, sub_zero]
    ring
  have trace : (∑ i, ∑ j, cos (x i-x j)) =
      (∑ i, cos (x i))^2 + (∑ i, sin (x i))^2 := by
    simp_rw [cos_sub, Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.sum_mul]
    ring
  simp_rw [← Finset.mul_sum, Finset.sum_sub_distrib] at sums
  rw [variance, trace, ← energy] at sums
  simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul,
    mul_one] at sums
  rw [div_mul_eq_mul_div, div_le_iff₀ (sq_pos_of_pos pi_pos)] at sums
  rw [← mul_div_assoc, le_div_iff₀ (by positivity : (0:ℝ)<10*h^2)]
  apply (mul_le_mul_iff_right₀ size).mp
  linarith [congrArg (fun a : ℝ => a*π^2) miss]

/-- A temporal test without a branch choice. Summing the extreme phases
first gives the pair hypothesis. -/
theorem gap (d p A S J : ℝ) (amp : 0 ≤ A)
    (pair : A ≤ d-2+2*|cos (S/2)|) (miss : d^2*p = d^2-A^2)
    (test : d^2*p < d^2-(d-2+J/2)^2) :
    J/2 < |S-π| := by
  have bound := abs_cos_sub_cos_le (S/2) (π/2)
  rw [cos_pi_div_two, sub_zero, ← sub_div, abs_div, abs_of_pos (by norm_num : (0 : ℝ) < 2)] at bound
  by_contra! near
  have le : A ≤ d-2+J/2 := by linarith
  have sq := pow_le_pow_left₀ amp le 2
  linarith

/-- A finite sequence starting below π cannot cross the guard band
if each upward step fits inside it. -/
theorem noCross (S : ℕ → ℝ) (J : ℝ) (T : ℕ)
    (init : S 0 < π)
    (guarded : ∀ i ≤ T, J/2 < |S i - π|)
    (step : ∀ i < T, S (i+1) - S i ≤ J) : S T < π := by
  induction T with
  | zero => exact init
  | succ n ih =>
    have before := ih (fun i h => guarded i (by omega)) (fun i h => step i (by omega))
    have a := guarded n (by omega)
    have b := guarded (n+1) (by omega)
    rw [abs_of_neg (sub_neg.mpr before)] at a
    by_contra! after
    rw [abs_of_nonneg (sub_nonneg.mpr after)] at b
    linarith [step n (by omega)]

/-- For six opposite null directions, mixed stress components cancel.
L plus and minus are integrated optical losses in one common frame.
The two flux inequalities require a physical source calibration and
a null response, neither supplied by the detector. -/
theorem optical (E P k B : ℝ) (J D L R : Fin 3 → ℝ)
    (coupling : 0 ≤ k) (source : B ≤ E)
    (pressure : ∑ i, D i = P)
    (plus : ∀ i, k*(E+2*J i+D i) ≤ L i)
    (minus : ∀ i, k*(E-2*J i+D i) ≤ R i) :
    k*(B+P/3) ≤ (∑ i, (L i+R i))/6 := by
  have single (i : Fin 3) : 2*k*E+2*k*D i ≤ L i+R i := by
    linarith [plus i, minus i]
  have total := Finset.sum_le_sum (s := Finset.univ) fun i _ => single i
  rw [Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum, pressure] at total
  simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul,
    Nat.cast_ofNat] at total
  linarith [mul_le_mul_of_nonneg_left source coupling]

assert_no_sorry floorBlock
assert_no_sorry upperBlock
assert_no_sorry gap
assert_no_sorry noCross
assert_no_sorry optical
#print axioms floorBlock
#print axioms noCross
#print axioms optical

end Shuttle.Fringe
