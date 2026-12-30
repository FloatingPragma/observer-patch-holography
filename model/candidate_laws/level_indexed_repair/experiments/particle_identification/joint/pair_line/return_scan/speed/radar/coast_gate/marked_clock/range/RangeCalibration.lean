import Mathlib.Tactic

/-! A comparison of two source-sensitive arrivals need not assume equal rulers
or equal unobserved waits. These bounds describe one stationary reconstruction,
conditional on the independently calibrated lengths, durations and energy
fraction applying to the same free projectile. -/
namespace OPH.OpticalCoastRange

/-- A direct-to-returned length bound and a lower bound on the fraction of
the direct duration spent in free motion suffice. Unresolved nonnegative
latency on the reflected trial can only reduce this upper speed bound. -/
theorem speed_budget {ld lr td tr sd sr ratio lengthCap timeCap freeShare : ℝ}
    (ruler : 0 < lr) (clock : 0 < td) (share : 0 < freeShare)
    (cap : 0 ≤ lengthCap) (motion : 0 ≤ sr) (forward : 0 ≤ ratio)
    (lengths : ld ≤ lengthCap * lr)
    (direct : freeShare * td ≤ sd) (reflected : sr ≤ tr)
    (times : tr ≤ timeCap * td)
    (speeds : (ratio * lr) * sd = ld * sr) :
    ratio ≤ lengthCap * timeCap / freeShare := by
  apply (le_div_iff₀ share).2
  apply (mul_le_mul_iff_left₀ (mul_pos ruler clock)).mp
  calc
    (ratio * freeShare) * (lr * td) = (ratio * lr) * (freeShare * td) := by ring
    _ ≤ (ratio * lr) * sd := mul_le_mul_of_nonneg_left direct (mul_nonneg forward ruler.le)
    _ = ld * sr := speeds
    _ ≤ (lengthCap * lr) * sr := mul_le_mul_of_nonneg_right lengths motion
    _ ≤ (lengthCap * lr) * (timeCap * td) :=
      mul_le_mul_of_nonneg_left (reflected.trans times) (mul_nonneg cap ruler.le)
    _ = (lengthCap * timeCap) * (lr * td) := by ring

/-- The same projectile has incident energy one, returned energy f, and
squared rest energy b. Propagation on its mass shell implies this bound
without specifying the target's mass or assuming an elastic target recoil. -/
theorem projectile_mass_budget {f b p q ratio speedCap : ℝ}
    (incident : p^2 = 1 - b) (returned : q^2 = f^2 - b)
    (speeds : ratio * q = f * p)
    (nonnegative : 0 ≤ ratio) (upper : ratio ≤ speedCap)
    (gap : 0 < speedCap^2 - f^2) :
    b ≤ f^2 * (speedCap^2 - 1) / (speedCap^2 - f^2) := by
  have shell : b * (ratio^2 - f^2) = f^2 * (ratio^2 - 1) := by
    have square := congrArg (fun x : ℝ => x^2) speeds
    dsimp only at square
    linear_combination -square + ratio^2 * returned - f^2 * incident
  have more := mul_nonneg (sub_nonneg.mpr upper) (add_nonneg (nonnegative.trans upper) nonnegative)
  have slack : 0 ≤ speedCap^2 - ratio^2 := by nlinarith only [more]
  have kinetic : 0 ≤ f^2 - b := by rw [← returned]; exact sq_nonneg q
  apply (le_div_iff₀ gap).2
  nlinarith only [shell, mul_nonneg slack kinetic]

/-- Example budgets for calibrated equal lengths, no direct delay, and
an independently determined energy fraction of one third. -/
example : (1 / 3 : ℝ)^2 * ((5 / 4)^2 - 1) / ((5 / 4)^2 - (1 / 3)^2) = 9/209 := by
  norm_num
example : (1 / 3 : ℝ)^2 * ((75 / 56)^2 - 1) / ((75 / 56)^2 - (1 / 3)^2) =
    2489/47489 := by norm_num

/-- On a finite absorbing chart the residual of the paid balance depends on
a finite signature comprising final holdings, door remainders and bounded
external withdrawals. The signature may collect *all* arms and buyers.
If L is the invertible grounded balance operator, one common pair of positive
doses recovers every ideal work column exactly as an increment. -/
theorem exact_finite_increment {ι σ : Type*} [Fintype σ]
    (L : (ι → ℝ) →ₗ[ℝ] (ι → ℝ)) (unique : Function.Injective L)
    (stamp : ℕ → σ) (observed : ℕ → ι → ℝ) (error : σ → ι → ℝ)
    (ideal input : ι → ℝ) (column : L ideal = input)
    (balance : ∀ n : ℕ, L (observed n) = (n : ℝ) • input + error (stamp n)) :
    ∃ m n : ℕ, 0 < m ∧ m < n ∧ n ≤ Fintype.card σ + 1 ∧ stamp m = stamp n ∧
      observed n - observed m = ((n : ℝ) - (m : ℝ)) • ideal := by
  let f : Fin (Fintype.card σ + 1) → σ := fun i => stamp (i.val + 1)
  obtain ⟨a, b, hab, same⟩ := Fintype.exists_ne_map_eq_of_card_lt f (by simp)
  have different : a.val ≠ b.val := fun equal => hab (Fin.ext equal)
  have ordered : ∃ m n : ℕ, 0 < m ∧ m < n ∧ n ≤ Fintype.card σ + 1 ∧
      stamp m = stamp n := by
    rcases lt_or_gt_of_ne different with less | more
    · exact ⟨a.val + 1, b.val + 1, by omega, by omega, b.isLt, same⟩
    · exact ⟨b.val + 1, a.val + 1, by omega, by omega, a.isLt, same.symm⟩
  obtain ⟨m, n, pos, inc, bound, matched⟩ := ordered
  refine ⟨m, n, pos, inc, bound, matched, unique ?_⟩
  rw [map_sub, balance, balance, matched, map_smul, column]
  ext i
  simp only [Pi.sub_apply, Pi.add_apply, Pi.smul_apply, smul_eq_mul]
  ring

end OPH.OpticalCoastRange
