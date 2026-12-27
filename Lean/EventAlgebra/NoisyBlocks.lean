import ObservableNormalForms.Stochastic
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# Small errors keep the outcome close

WHAT IS READ.  Real sequences.  `d t` is the expected distance of a run to the settled states after
`t` steps of work, `τ m` the step at which block `m` of work starts (the block ends are fixed in
advance), and `e m = d (τ m)` the expected distance at the start of block `m`.  For part (c),
`M₁ t` and `M₂ t` are the expected readings of two runs and `Mstar` the reading of the settled
state.

WHAT IS ASSUMED (the hypotheses of Theorem `thm:noisy` of the consensus paper, with expectations
already taken).  Every block brings the expected distance down by a factor `κ` with `0 ≤ κ < 1` up
to an error `ε`: `e (m + 1) ≤ κ e m + ε`.  Within block `m` the expected distance never exceeds
`A e m + β`, with `0 ≤ A`.  For (c), the expected reading of each run lies within `L` times its
expected distance of the reading of the settled state, with `0 ≤ L`.  Taking expectations of the
conditional hypothesis of the paper is the step left to the reader; the hypotheses here are the
resulting inequalities between real numbers.

WHAT IS PROVED.
* (a) `block_iterate`: `e m ≤ κ^m e 0 + ε (1 - κ^m) / (1 - κ)`.  `kernel_block` and
  `kernel_noisy_a` show that the expectations of one finite Markov kernel with an affine drift
  bound satisfy the block hypothesis, so (a) contains
  `ObservableNormalForms.FiniteMarkovKernel.finite_markov_drift_iteration`.
* (b) `noisy_eventually`: for every `η > 0`, from some step on, `d t ≤ A ε / (1 - κ) + β + η`
  (the paper's bound on the limit superior, stated without `limsup`); `noisy_tendsto`: with
  `ε = β = 0` and `d ≥ 0` the
  expected distance tends to `0`.
* (c) `two_runs_close`: for every `η > 0`, from some step on, the expected readings of two runs
  differ by at most `2 L (A ε / (1 - κ) + β) + η`.
-/

namespace OPH.NoisyBlocks

open Filter Topology

/-! ## (a) The block iteration -/

/-- **(a) The expected distance at the start of block `m`.**  If every block brings the expected
distance down by the factor `κ`, `0 ≤ κ < 1`, up to the error `ε`, then after `m` blocks it is at
most `κ^m e 0 + ε (1 - κ^m) / (1 - κ)`. -/
theorem block_iterate {e : ℕ → ℝ} {κ ε : ℝ} (hκ0 : 0 ≤ κ) (hκ1 : κ < 1)
    (h : ∀ m, e (m + 1) ≤ κ * e m + ε) (m : ℕ) :
    e m ≤ κ ^ m * e 0 + ε * (1 - κ ^ m) / (1 - κ) := by
  have h1 : (1 - κ) ≠ 0 := (sub_pos.mpr hκ1).ne'
  induction m with
  | zero => simp
  | succ m ih =>
    calc e (m + 1) ≤ κ * e m + ε := h m
      _ ≤ κ * (κ ^ m * e 0 + ε * (1 - κ ^ m) / (1 - κ)) + ε := by
          have := mul_le_mul_of_nonneg_left ih hκ0
          linarith
      _ = κ ^ (m + 1) * e 0 + ε * (1 - κ ^ (m + 1)) / (1 - κ) := by
          have hsplit : ε * (1 - κ ^ (m + 1)) / (1 - κ)
              = κ * (ε * (1 - κ ^ m) / (1 - κ)) + ε * ((1 - κ) / (1 - κ)) := by ring
          rw [hsplit, div_self h1]
          ring

/-- **The start of a block in closed form.**  Under the hypotheses of `block_iterate`, the expected
distance at the start of block `m` is at most `ε / (1 - κ) + κ^m |e 0 - ε / (1 - κ)|`. -/
theorem block_start_bound {e : ℕ → ℝ} {κ ε : ℝ} (hκ0 : 0 ≤ κ) (hκ1 : κ < 1)
    (h : ∀ m, e (m + 1) ≤ κ * e m + ε) (m : ℕ) :
    e m ≤ ε / (1 - κ) + κ ^ m * |e 0 - ε / (1 - κ)| := by
  have ha := block_iterate hκ0 hκ1 h m
  have heq : κ ^ m * e 0 + ε * (1 - κ ^ m) / (1 - κ)
      = ε / (1 - κ) + κ ^ m * (e 0 - ε / (1 - κ)) := by ring
  have hle : κ ^ m * (e 0 - ε / (1 - κ)) ≤ κ ^ m * |e 0 - ε / (1 - κ)| :=
    mul_le_mul_of_nonneg_left (le_abs_self _) (pow_nonneg hκ0 m)
  linarith

/-! ## (a) for one finite kernel -/

section Kernel

open ObservableNormalForms

variable {S : Type*} [Fintype S] (K : FiniteMarkovKernel S)

/-- The expectation after `n + 1` kernel steps is the expectation after `n` steps of the
expectation after one step. -/
theorem iterate_succ' (V : S → ℝ) (n : ℕ) :
    K.iterateExpectation (n + 1) V = K.iterateExpectation n (K.apply V) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    show K.apply (K.iterateExpectation (n + 1) V) = K.apply (K.iterateExpectation n (K.apply V))
    rw [ih]

/-- Kernel expectations keep the order of observables. -/
theorem iterate_mono {V W : S → ℝ} (h : ∀ x, V x ≤ W x) (n : ℕ) (x : S) :
    K.iterateExpectation n V x ≤ K.iterateExpectation n W x := by
  induction n generalizing x with
  | zero => exact h x
  | succ n ih => exact K.apply_mono (fun y => ih y) x

/-- Kernel expectations of `a V + b` are `a` times those of `V` plus `b`. -/
theorem iterate_affine (a b : ℝ) (V : S → ℝ) (n : ℕ) (x : S) :
    K.iterateExpectation n (fun y => a * V y + b) x = a * K.iterateExpectation n V x + b := by
  induction n generalizing x with
  | zero => rfl
  | succ n ih =>
    show K.apply (K.iterateExpectation n (fun y => a * V y + b)) x
      = a * K.apply (K.iterateExpectation n V) x + b
    rw [show K.iterateExpectation n (fun y => a * V y + b)
      = fun y => a * K.iterateExpectation n V y + b from funext ih]
    exact K.apply_affine a b _ x

/-- **One kernel satisfies the block hypothesis.**  If one step of a finite Markov kernel brings
the observable `V` down to `κ V + ε`, the expectations `e n = E_x[V(X_n)]` satisfy
`e (n + 1) ≤ κ e n + ε`. -/
theorem kernel_block {V : S → ℝ} {κ ε : ℝ} (hdrift : ∀ x, K.apply V x ≤ κ * V x + ε)
    (n : ℕ) (x : S) :
    K.iterateExpectation (n + 1) V x ≤ κ * K.iterateExpectation n V x + ε := by
  rw [iterate_succ']
  calc K.iterateExpectation n (K.apply V) x
      ≤ K.iterateExpectation n (fun y => κ * V y + ε) x := iterate_mono K hdrift n x
    _ = κ * K.iterateExpectation n V x + ε := iterate_affine K κ ε V n x

/-- **(a) for one finite kernel**, obtained from `block_iterate`: the bound of
`finite_markov_drift_iteration`. -/
theorem kernel_noisy_a {V : S → ℝ} {κ ε : ℝ} (hκ0 : 0 ≤ κ) (hκ1 : κ < 1)
    (hdrift : ∀ x, K.apply V x ≤ κ * V x + ε) (n : ℕ) (x : S) :
    K.iterateExpectation n V x ≤ κ ^ n * V x + ε * (1 - κ ^ n) / (1 - κ) :=
  block_iterate (e := fun m => K.iterateExpectation m V x) hκ0 hκ1
    (fun m => kernel_block K hdrift m x) n

end Kernel

/-! ## (b) Fixed block ends -/

/-- With block ends `τ 0 = 0 < τ 1 < τ 2 < ⋯`, every step lies in exactly one block. -/
theorem block_index {τ : ℕ → ℕ} (hτ : StrictMono τ) (h0 : τ 0 = 0) (t : ℕ) :
    ∃ m, τ m ≤ t ∧ t < τ (m + 1) := by
  induction t with
  | zero =>
    have := hτ Nat.zero_lt_one
    exact ⟨0, by omega, by simpa [h0] using this⟩
  | succ t ih =>
    obtain ⟨m, h1, h2⟩ := ih
    by_cases h : t + 1 < τ (m + 1)
    · exact ⟨m, by omega, h⟩
    · have h3 : τ (m + 1) < τ (m + 1 + 1) := hτ (by omega)
      exact ⟨m + 1, by omega, by omega⟩

/-- A step at or after the start of block `M` lies in a block `m ≥ M`. -/
theorem block_index_ge {τ : ℕ → ℕ} (hτ : StrictMono τ) {t m M : ℕ} (hm : t < τ (m + 1))
    (hM : τ M ≤ t) : M ≤ m := by
  by_contra hlt
  have := hτ.monotone (show m + 1 ≤ M by omega)
  omega

/-- **(b) In the long run the expected distance stays below `A ε / (1 - κ) + β`.**  If every block
brings the expected distance down by the factor `κ`, `0 ≤ κ < 1`, up to `ε`, the block ends are
fixed, and within block `m` the expected distance never exceeds `A e m + β` with `0 ≤ A`, then for
every `η > 0` the expected distance is at most `A ε / (1 - κ) + β + η` from some step on. -/
theorem noisy_eventually {d : ℕ → ℝ} {τ : ℕ → ℕ} {κ ε A β : ℝ}
    (hτ : StrictMono τ) (h0 : τ 0 = 0) (hκ0 : 0 ≤ κ) (hκ1 : κ < 1) (hA : 0 ≤ A)
    (hblock : ∀ m, d (τ (m + 1)) ≤ κ * d (τ m) + ε)
    (hwithin : ∀ m t, τ m ≤ t → t < τ (m + 1) → d t ≤ A * d (τ m) + β)
    {η : ℝ} (hη : 0 < η) :
    ∃ T, ∀ t ≥ T, d t ≤ A * ε / (1 - κ) + β + η := by
  have hlim : Tendsto (fun m : ℕ => A * |d (τ 0) - ε / (1 - κ)| * κ ^ m) atTop (𝓝 0) := by
    have := (tendsto_pow_atTop_nhds_zero_of_lt_one hκ0 hκ1).const_mul
      (A * |d (τ 0) - ε / (1 - κ)|)
    rwa [mul_zero] at this
  obtain ⟨M, hM⟩ := eventually_atTop.1 ((tendsto_order.1 hlim).2 η hη)
  refine ⟨τ M, fun t ht => ?_⟩
  obtain ⟨m, hm1, hm2⟩ := block_index hτ h0 t
  have hMm : M ≤ m := block_index_ge hτ hm2 ht
  have hstart : d (τ m) ≤ ε / (1 - κ) + κ ^ m * |d (τ 0) - ε / (1 - κ)| :=
    block_start_bound (e := fun m => d (τ m)) hκ0 hκ1 hblock m
  have hsmall := hM m hMm
  have hw := hwithin m t hm1 hm2
  have hAe := mul_le_mul_of_nonneg_left hstart hA
  have hid : A * (ε / (1 - κ) + κ ^ m * |d (τ 0) - ε / (1 - κ)|)
      = A * ε / (1 - κ) + A * |d (τ 0) - ε / (1 - κ)| * κ ^ m := by ring
  linarith

/-- **(b) Without errors the distance tends to zero.**  With `ε = β = 0` and distances that are
never negative, the expected distance tends to `0`. -/
theorem noisy_tendsto {d : ℕ → ℝ} {τ : ℕ → ℕ} {κ A : ℝ}
    (hτ : StrictMono τ) (h0 : τ 0 = 0) (hκ0 : 0 ≤ κ) (hκ1 : κ < 1) (hA : 0 ≤ A)
    (hnn : ∀ t, 0 ≤ d t) (hblock : ∀ m, d (τ (m + 1)) ≤ κ * d (τ m))
    (hwithin : ∀ m t, τ m ≤ t → t < τ (m + 1) → d t ≤ A * d (τ m)) :
    Tendsto d atTop (𝓝 0) := by
  rw [Metric.tendsto_atTop]
  intro η hη
  obtain ⟨T, hT⟩ := noisy_eventually (ε := 0) (β := 0) hτ h0 hκ0 hκ1 hA
    (fun m => by simpa using hblock m) (fun m t h1 h2 => by simpa using hwithin m t h1 h2)
    (half_pos hη)
  refine ⟨T, fun t ht => ?_⟩
  have h1 := hT t ht
  have h2 : A * 0 / (1 - κ) + 0 + η / 2 = η / 2 := by ring
  rw [Real.dist_eq, sub_zero, abs_of_nonneg (hnn t)]
  linarith

/-! ## (c) Two runs -/

/-- **(c) Two runs differ little in what observers read.**  Let two runs satisfy the hypotheses of
`noisy_eventually` with the same `κ, ε, A, β` (each with its own fixed block ends), and let the
expected reading of each run lie within `L` times its expected distance of the reading `Mstar` of
the settled state, `0 ≤ L`.  Then for every `η > 0`, from some step on, the expected readings of the
two runs differ by at most `2 L (A ε / (1 - κ) + β) + η`. -/
theorem two_runs_close {d₁ d₂ M₁ M₂ : ℕ → ℝ} {τ₁ τ₂ : ℕ → ℕ} {κ ε A β L Mstar : ℝ}
    (hτ₁ : StrictMono τ₁) (h0₁ : τ₁ 0 = 0) (hτ₂ : StrictMono τ₂) (h0₂ : τ₂ 0 = 0)
    (hκ0 : 0 ≤ κ) (hκ1 : κ < 1) (hA : 0 ≤ A) (hL : 0 ≤ L)
    (hblock₁ : ∀ m, d₁ (τ₁ (m + 1)) ≤ κ * d₁ (τ₁ m) + ε)
    (hwithin₁ : ∀ m t, τ₁ m ≤ t → t < τ₁ (m + 1) → d₁ t ≤ A * d₁ (τ₁ m) + β)
    (hblock₂ : ∀ m, d₂ (τ₂ (m + 1)) ≤ κ * d₂ (τ₂ m) + ε)
    (hwithin₂ : ∀ m t, τ₂ m ≤ t → t < τ₂ (m + 1) → d₂ t ≤ A * d₂ (τ₂ m) + β)
    (hM₁ : ∀ t, |M₁ t - Mstar| ≤ L * d₁ t) (hM₂ : ∀ t, |M₂ t - Mstar| ≤ L * d₂ t)
    {η : ℝ} (hη : 0 < η) :
    ∃ T, ∀ t ≥ T, |M₁ t - M₂ t| ≤ 2 * L * (A * ε / (1 - κ) + β) + η := by
  have hpos : 0 < 2 * L + 1 := by linarith
  have hη' : 0 < η / (2 * L + 1) := div_pos hη hpos
  obtain ⟨T₁, hT₁⟩ := noisy_eventually hτ₁ h0₁ hκ0 hκ1 hA hblock₁ hwithin₁ hη'
  obtain ⟨T₂, hT₂⟩ := noisy_eventually hτ₂ h0₂ hκ0 hκ1 hA hblock₂ hwithin₂ hη'
  refine ⟨max T₁ T₂, fun t ht => ?_⟩
  have e1 := hT₁ t (le_of_max_le_left ht)
  have e2 := hT₂ t (le_of_max_le_right ht)
  have l1 := mul_le_mul_of_nonneg_left e1 hL
  have l2 := mul_le_mul_of_nonneg_left e2 hL
  have hsplit : η / (2 * L + 1) * (2 * L + 1) = η := div_mul_cancel₀ η hpos.ne'
  have htri := abs_sub_le (M₁ t) Mstar (M₂ t)
  have hsym : |Mstar - M₂ t| = |M₂ t - Mstar| := abs_sub_comm _ _
  have hm1 := hM₁ t
  have hm2 := hM₂ t
  nlinarith

end OPH.NoisyBlocks

assert_no_sorry OPH.NoisyBlocks.block_iterate
assert_no_sorry OPH.NoisyBlocks.block_start_bound
assert_no_sorry OPH.NoisyBlocks.iterate_succ'
assert_no_sorry OPH.NoisyBlocks.kernel_block
assert_no_sorry OPH.NoisyBlocks.kernel_noisy_a
assert_no_sorry OPH.NoisyBlocks.block_index
assert_no_sorry OPH.NoisyBlocks.noisy_eventually
assert_no_sorry OPH.NoisyBlocks.noisy_tendsto
assert_no_sorry OPH.NoisyBlocks.two_runs_close

#print axioms OPH.NoisyBlocks.block_iterate
#print axioms OPH.NoisyBlocks.kernel_noisy_a
#print axioms OPH.NoisyBlocks.noisy_eventually
#print axioms OPH.NoisyBlocks.noisy_tendsto
#print axioms OPH.NoisyBlocks.two_runs_close
