import Mathlib.Tactic

namespace OPH.SpinRamsey

open scoped ComplexConjugate

/-- Numerators of the normalized SU(2) characters for one and two lifted
120-degree turns. For n = 2j+1 the sine character formula gives this table
at n mod 6. Isotropy of the measured ensemble is a physical premise. -/
private def numerators : ℕ → ℤ × ℤ
  | 1 => (1, 1)
  | 2 => (1, -1)
  | 4 => (-1, 1)
  | 5 => (-1, -1)
  | _ => (0, 0)

/-- The unnormalized trace recursion from tensoring by the fundamental
doublet uses fundamental traces +1 and -1 at the respective turns. -/
theorem trace_recursion (tr : ℕ → ℝ × ℝ) (empty : tr 0 = (0,0)) (one : tr 1 = (1,1))
    (step : ∀ n, tr (n+2) = ((tr (n+1)).1 - (tr n).1, -(tr (n+1)).2 - (tr n).2)) :
    ∀ n, tr n = (((numerators (n%6)).1 : ℝ), ((numerators (n%6)).2 : ℝ)) := by
  intro n
  induction n using Nat.twoStepInduction with
  | zero => simpa [numerators] using empty
  | one => simpa [numerators] using one
  | more n ih ihNext =>
    rw [step n, ihNext, ih]
    have bound := Nat.mod_lt n (by decide : 0 < 6)
    generalize hr : n%6 = r at bound ⊢
    have inc : (n+1)%6 = (r+1)%6 := by omega
    have twice : (n+2)%6 = (r+2)%6 := by omega
    rw [inc,twice]
    interval_cases r <;> norm_num [numerators]

noncomputable def first (n : ℕ) : ℝ := ((numerators (n % 6)).1 : ℝ) * (1 / n)
noncomputable def second (n : ℕ) : ℝ := ((numerators (n % 6)).2 : ℝ) * (1 / n)
private def rival (n : ℕ) : ℝ := if n = 2 then 0 else 1

/-- The half-spin signed contrast is 1, every other contrast is at most
1/4, the ambiguity from reversing the first quadrature is at most 2/5,
and every other second character is at least -1/5. -/
theorem dimension_bounds {n : ℕ} (hn : 0 < n) :
    3/4 * rival n ≤ 1 - (first n - second n) ∧
    -first n - second n ≤ 2/5 ∧ 3/10 * rival n ≤ second n + 1/2 := by
  by_cases small : n < 8
  · interval_cases n <;> norm_num [rival, first, second, numerators]
  · have large : 8 ≤ n := by omega
    have lower : (8:ℝ) ≤ n := by exact_mod_cast large
    have pos : (0:ℝ) < n := by linarith
    have lo : (0:ℝ) ≤ 1 / n := by positivity
    have hi : (1:ℝ) / n ≤ 1/8 := (div_le_iff₀ pos).mpr (by linarith)
    simp only [one_div] at lo
    rw [one_div (n : ℝ)] at hi
    have ne : n ≠ 2 := by omega
    have remainder := Nat.mod_lt n (by decide : 0 < 6)
    generalize eq : n % 6 = r at remainder
    interval_cases r <;> norm_num [rival, first, second, numerators, ne, eq] <;>
      constructor <;> linarith only [lo,hi]

theorem extremal_standards :
    first 2 - second 2 = 1 ∧ first 8 - second 8 = 1/4 ∧ second 5 = -1/5 := by
  norm_num [first,second,numerators]

variable {ι : Type*} [Fintype ι]

noncomputable def average (w : ι → ℝ) (n : ι → ℕ) (f : ℕ → ℝ) : ℝ :=
  ∑ i, w i * f (n i)

/-- Total mixture weight in all dimensions other than the spin-half doublet. -/
noncomputable def otherWeight (w : ι → ℝ) (n : ι → ℕ) : ℝ := average w n rival

private theorem affine_nonneg (w : ι → ℝ) (n : ι → ℕ) (hw : ∀ i, 0 ≤ w i)
    (norm : ∑ i, w i = 1) (dim : ∀ i, 0 < n i) (a b c k : ℝ)
    (bound : ∀ m, 0 < m → 0 ≤ a*first m + b*second m + c*rival m + k) :
    0 ≤ a*average w n first + b*average w n second + c*otherWeight w n + k := by
  have h := Finset.sum_nonneg (s := Finset.univ) (fun i _ => mul_nonneg (hw i) (bound _ (dim i)))
  have move (i : ι) : w i * (a*first (n i) + b*second (n i) + c*rival (n i) + k) =
      a*(w i*first (n i)) + b*(w i*second (n i)) + c*(w i*rival (n i)) + k*w i := by ring
  simp_rw [move] at h
  simp only [Finset.sum_add_distrib, ← Finset.mul_sum, norm, mul_one] at h
  exact h

theorem mixture_bounds (w : ι → ℝ) (n : ι → ℕ) (hw : ∀ i, 0 ≤ w i)
    (norm : ∑ i, w i = 1) (dim : ∀ i, 0 < n i) :
    3/4 * otherWeight w n ≤ 1 - (average w n first - average w n second) ∧
    -average w n first - average w n second ≤ 2/5 ∧
    3/10 * otherWeight w n ≤ average w n second + 1/2 := by
  have one := affine_nonneg w n hw norm dim (-1) 1 (-(3/4)) 1
    (fun m hm => by linarith only [(dimension_bounds hm).1])
  have two := affine_nonneg w n hw norm dim 1 1 0 (2/5)
    (fun m hm => by linarith only [(dimension_bounds hm).2.1])
  have three := affine_nonneg w n hw norm dim 0 1 (-(3/10)) (1/2)
    (fun m hm => by linarith only [(dimension_bounds hm).2.2])
  exact ⟨by linarith only [one], by linarith only [two], by linarith only [three]⟩

/-- Zero-turn referenced complex visibilities must acquire the same unit
phase per pass. The two-turn phase is its square. -/
noncomputable def compensated (z₁ z₂ : ℂ) : ℝ :=
  (z₂ * (conj z₁)^2).re / ‖z₁‖^2

theorem cancel_phase (u : ℂ) (x y : ℝ) (unit : ‖u‖ = 1) (visible : x ≠ 0) :
    compensated (u*x) (u^2*y) = y := by
  have cancel : u * conj u = 1 := by rw [Complex.mul_conj', unit]; norm_num
  have numerator : (u^2*(y:ℂ)) * (conj (u*(x:ℂ)))^2 = ((y*x^2:ℝ):ℂ) := by
    rw [map_mul, Complex.conj_ofReal]
    calc
      _ = (u*conj u)^2 * ((y*x^2:ℝ):ℂ) := by push_cast; ring
      _ = _ := by rw [cancel]; simp
  unfold compensated
  rw [numerator, Complex.ofReal_re, norm_mul, unit, one_mul, Complex.norm_real,
    Real.norm_eq_abs, sq_abs]
  exact (div_eq_iff (pow_ne_zero _ visible)).mpr rfl

/-- Above the integer-spin ambiguity ceiling, the phase-independent score
equals the true signed contrast and retains its sharp impurity bound. -/
theorem compensated_gap (w : ι → ℝ) (n : ι → ℕ) (hw : ∀ i, 0 ≤ w i)
    (norm : ∑ i, w i = 1) (dim : ∀ i, 0 < n i) (u : ℂ) (unit : ‖u‖ = 1)
    (visible : average w n first ≠ 0) (z₁ z₂ : ℂ)
    (once : z₁ = u * average w n first) (twice : z₂ = u^2 * average w n second)
    (resolved : 2/5 < ‖z₁‖ - compensated z₁ z₂) :
    ‖z₁‖ - compensated z₁ z₂ = average w n first - average w n second ∧
    3/4 * otherWeight w n ≤ 1 - (‖z₁‖ - compensated z₁ z₂) := by
  obtain ⟨trueGap, ambiguity, _⟩ := mixture_bounds w n hw norm dim
  have correct : compensated z₁ z₂ = average w n second := by
    rw [once,twice, cancel_phase _ _ _ unit visible]
  have magnitude : ‖z₁‖ = |average w n first| := by
    rw [once,norm_mul,unit,one_mul,Complex.norm_real,Real.norm_eq_abs]
  rw [magnitude,correct] at resolved ⊢
  by_cases pos : 0 ≤ average w n first
  · rw [abs_of_nonneg pos]
    exact ⟨rfl, trueGap⟩
  · rw [abs_of_neg (lt_of_not_ge pos)] at resolved
    exact False.elim ((not_lt_of_ge ambiguity) resolved)

end OPH.SpinRamsey
