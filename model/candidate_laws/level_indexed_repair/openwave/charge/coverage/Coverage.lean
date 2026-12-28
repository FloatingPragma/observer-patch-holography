import Mathlib

/-! Full-turn charge certification in a finite observer sector. Charges may
be arbitrary real numbers. The transfer law connecting charge and phase,
the calibration of exactly one electron turn and coverage are hypotheses. -/
namespace OPH.ChargeCoverage

open BigOperators

/-- A zero cosine deficit forces integrality on every positively weighted
charge, without an input lattice or a bound on the sharp charges. -/
theorem bright_turn {ι : Type*} [Fintype ι] (q w : ι → ℝ)
    (positive : ∀ i, 0 ≤ w i)
    (bright : ∑ i, w i * (1 - Real.cos (q i * (2 * Real.pi))) = 0)
    (i : ι) (enrolled : 0 < w i) : ∃ z : ℤ, q i = z := by
  classical
  have nonnegative (j : ι) : 0 ≤ w j * (1 - Real.cos (q j * (2 * Real.pi))) :=
    mul_nonneg (positive j) (sub_nonneg.mpr (Real.cos_le_one _))
  have upper := Finset.single_le_sum (f := fun j => w j * (1 - Real.cos (q j * (2 * Real.pi))))
    (fun j _ => nonnegative j) (Finset.mem_univ i)
  rw [bright] at upper
  have eq := (mul_eq_zero.mp (le_antisymm upper (nonnegative i))).resolve_left (ne_of_gt enrolled)
  obtain ⟨z,h⟩ := (Real.cos_eq_one_iff _).mp (by linarith)
  have nz : (2*Real.pi : ℝ) ≠ 0 := by positivity
  exact ⟨z, (mul_right_cancel₀ nz h).symm⟩

/-- A finite population with a known minimum weight has an exact
exclusion from a strict positive margin in the full-turn contrast. -/
theorem exclude_sector {ι : Type*} [Fintype ι] (w loss : ι → ℝ)
    (positive : ∀ i, 0 ≤ w i) (nonneg : ∀ i, 0 ≤ loss i)
    {p gap : ℝ} (gap_pos : 0 < gap)
    (bright : ∑ i, w i * loss i < p * gap)
    (i : ι) (covered : p ≤ w i) : loss i < gap := by
  classical
  have upper := Finset.single_le_sum (f := fun j => w j * loss j)
    (fun j _ => mul_nonneg (positive j) (nonneg j)) (Finset.mem_univ i)
  by_contra! he
  have lower := mul_le_mul covered he (le_of_lt gap_pos) (positive i)
  linarith

/-- Starting from a seed span, adjoining every one-step image increases
dimension until the invariant span has been reached. A plateau must occur
within ambient dimension minus the starting dimension. -/
theorem dimension_plateau (rank : ℕ → ℕ) (d : ℕ) (bounded : ∀ k, rank k ≤ d) :
    ∃ k ≤ d - rank 0, rank (k+1) ≤ rank k := by
  by_contra! strict
  have grows : ∀ k ≤ d - rank 0 + 1, rank 0 + k ≤ rank k := by
    intro k
    induction k with
    | zero => simp
    | succ k ih =>
      intro hk
      have h := ih (by omega)
      have s := strict k (by omega)
      omega
  have h := grows (d - rank 0 + 1) (by omega)
  have b := bounded (d - rank 0 + 1)
  omega

/-- Closure under the entire actual branch grammar extends one checked
orbit bound to all finite preparations. -/
theorem words_stay {V : Type*} {Cmd : Type*} (K : Set V) (f : Cmd → V → V)
    (stable : ∀ c x, x ∈ K → f c x ∈ K) (w : List Cmd) {v : V} (seed : v ∈ K) :
    w.foldl (fun x c => f c x) v ∈ K := by
  induction w generalizing v with
  | nil => exact seed
  | cons c cs ih => exact ih (stable c v seed)

/-- The response may depend arbitrarily on the joint late preparations.
Only concatenation additivity and one matched 162-grant calibration are
needed to force the value of every two-source word for a real meter. -/
theorem pooled_value (F : ℕ → ℕ → ℝ)
    (add : ∀ a b c d, F (a+c) (b+d) = F a b + F c d)
    (matching : F 162 0 = F 0 162) (m n : ℕ) :
    F m n = ((m + n : ℕ) : ℝ) * F 1 0 := by
  have z : F 0 0 = 0 := by linarith [add 0 0 0 0]
  have left (k : ℕ) : F k 0 = (k : ℝ) * F 1 0 := by
    induction k with
    | zero => simpa using z
    | succ k ih =>
      simpa [Nat.cast_succ, add_mul, ih] using add k 0 1 0
  have right (k : ℕ) : F 0 k = (k : ℝ) * F 0 1 := by
    induction k with
    | zero => simpa using z
    | succ k ih =>
      simpa [Nat.cast_succ, add_mul, ih] using add 0 k 0 1
  have eq : F 1 0 = F 0 1 := by
    rw [left 162, right 162] at matching
    norm_num at matching
    linarith
  have split := add m 0 0 n
  simpa [left m, right n, ← eq, add_mul] using split

/-- In the native class coordinates g₀=(1,0), g₁=(-1,1), a doubled
class has even first coordinate modulo 162. -/
theorem no_half_class (x k : ℤ) : 2*x ≠ 1+162*k ∧ 2*x ≠ -1+162*k := by omega

/-- Nonnegative unknown outlet gains bound the second singly funded
response relative to the first using the two measured cycle vectors. -/
theorem positive_gain {even odd : ℝ} (he : 0 ≤ even) (ho : 0 ≤ odd) :
    13*(28*even+26*odd) ≤ 14*(26*even+28*odd) ∧
    13*(26*even+28*odd) ≤ 14*(28*even+26*odd) := by
  constructor <;> linarith

end OPH.ChargeCoverage
