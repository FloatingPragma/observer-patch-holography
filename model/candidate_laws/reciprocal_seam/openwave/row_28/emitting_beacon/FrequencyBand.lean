import Mathlib

/-! Nonuniform receiver-clock readback. The hypotheses on the stable
emitter, comoving motion, prompt rays, and proper clock are external. -/
namespace OPH.ReciprocalSeam.EmittingBeacon

noncomputable def sums (g : ℝ) (a b : ℕ) : ℝ :=
  ∑ i ∈ Finset.Ico a b, g ^ i

theorem sums_pos {g : ℝ} (hg : 0 < g) {a b : ℕ} (hab : a < b) :
    0 < sums g a b := by
  unfold sums
  exact Finset.sum_pos (fun i _ => pow_pos hg i) (Finset.nonempty_Ico.mpr hab)

private theorem pair_power_lt {x y : ℝ} (hx : 0 < x) (hxy : x < y)
    {i j : ℕ} (hij : i < j) :
    x ^ j * y ^ i < y ^ j * x ^ i := by
  have hsplit : i + (j - i) = j := by omega
  have hex (z : ℝ) : z ^ j = z ^ i * z ^ (j - i) := by rw [← hsplit, pow_add, hsplit]
  have hpow : x ^ (j - i) < y ^ (j - i) :=
    pow_lt_pow_left₀ hxy hx.le (by omega)
  have hpos : 0 < x ^ i * y ^ i := mul_pos (pow_pos hx i) (pow_pos (hx.trans hxy) i)
  calc
    x ^ j * y ^ i = (x ^ i * y ^ i) * x ^ (j - i) := by rw [hex x]; ring
    _ < (x ^ i * y ^ i) * y ^ (j - i) := mul_lt_mul_of_pos_left hpow hpos
    _ = y ^ j * x ^ i := by rw [hex y]; ring

/-- The increment ratio identifies the gain on any two strictly
ordered, nonempty clock intervals. The intervals may touch or have a gap. -/
theorem separated_ratio_strict {a b c d : ℕ} (hab : a < b) (hbc : b ≤ c)
    (hcd : c < d) {x y : ℝ} (hx : 0 < x) (hxy : x < y) :
    sums x c d / sums x a b < sums y c d / sums y a b := by
  apply (div_lt_div_iff₀ (sums_pos hx hab) (sums_pos (hx.trans hxy) hab)).mpr
  unfold sums
  simp only [Finset.sum_mul, Finset.mul_sum]
  apply Finset.sum_lt_sum_of_nonempty (Finset.nonempty_Ico.mpr hab)
  intro i hi
  apply Finset.sum_lt_sum_of_nonempty (Finset.nonempty_Ico.mpr hcd)
  intro j hj
  exact pair_power_lt hx hxy (by
    have hi' := (Finset.mem_Ico.mp hi).2
    have hj' := (Finset.mem_Ico.mp hj).1
    omega)

theorem read_increment (A B g : ℝ) {a b : ℕ} (hab : a ≤ b) :
    (A + B * g ^ b) - (A + B * g ^ a) = B * (g - 1) * sums g a b := by
  have ht : sums g a b * (g - 1) = g ^ b - g ^ a :=
    geom_sum_Ico_mul g hab
  calc
    (A + B * g ^ b) - (A + B * g ^ a) = B * (g ^ b - g ^ a) := by ring
    _ = B * (g - 1) * sums g a b := by rw [← ht]; ring

theorem first_three_increment_ratio (A B g : ℝ)
    (hg : 0 < g) (hg₁ : g ≠ 1) (hB : B ≠ 0)
    {a b c : ℕ} (hab : a < b) (hbc : b < c) :
    ((A + B * g ^ c) - (A + B * g ^ b)) /
      ((A + B * g ^ b) - (A + B * g ^ a)) = sums g b c / sums g a b := by
  rw [read_increment A B g hbc.le, read_increment A B g hab.le]
  field_simp [hB, sub_ne_zero.mpr hg₁, (sums_pos hg hab).ne']

/-- Freeze the first three inverse-frequency records and the held
reception time. No emitted frequency value or common zero enters. -/
theorem held_inverse_frequency (A B g : ℝ) (hg : 0 < g)
    {a b c d : ℕ} (hab : a < b) (hcd : c ≤ d) :
    A + B * g ^ d =
      (A + B * g ^ c) +
      ((A + B * g ^ b) - (A + B * g ^ a)) *
      (sums g c d / sums g a b) := by
  rw [read_increment A B g hab.le]
  have hn : sums g a b ≠ 0 := (sums_pos hg hab).ne'
  have hc := read_increment A B g hcd
  field_simp
  nlinarith [congrArg (fun x => sums g a b * x) hc]

/-- Strictly ordered inverse-frequency records identify at most one
positive gain under the exponential affine form. -/
theorem gain_unique {a b c : ℕ} (hab : a < b) (hbc : b < c)
    {x y : ℝ} (hx : 0 < x) (hy : 0 < y)
    (h : sums x b c / sums x a b = sums y b c / sums y a b) : x = y := by
  rcases lt_trichotomy x y with hlt | heq | hgt
  · exact False.elim ((ne_of_lt (separated_ratio_strict hab le_rfl hbc hx hlt)) h)
  · exact heq
  · exact False.elim ((ne_of_lt (separated_ratio_strict hab le_rfl hbc hy hgt)) h.symm)

/-- A fitted gain above one is required if the observed ratio exceeds
the duration ratio at gain one, rather than merely exhibiting drift. -/
theorem gain_gt_one_of_ratio {a b c : ℕ} (hab : a < b) (hbc : b < c)
    {g : ℝ} (hg : 0 < g)
    (read : sums 1 b c / sums 1 a b < sums g b c / sums g a b) : 1 < g := by
  rcases lt_trichotomy g 1 with h | h | h
  · exact False.elim ((not_lt_of_ge (separated_ratio_strict hab le_rfl hbc hg h).le) read)
  · subst g
    exact False.elim ((lt_irrefl _) read)
  · exact h

/-- Two prompt flights with the same null-flight constant, grouped
as one finite period. Here R and S are exponentials of the first
receive/send times and e,f of the two elapsed proper periods. -/
theorem finite_mark_null_identity (S R K e f : ℝ)
    (h₀ : S = R + K) (h₁ : S * e = R * f + K) (he : 1 - e ≠ 0) :
    ((1 - f) / (1 - e) - 1) * R = K := by
  rw [h₀] at h₁
  calc
    ((1 - f) / (1 - e) - 1) * R = (e - f) * R / (1 - e) := by
      field_simp [he]
      ring
    _ = K := (div_eq_iff he).mpr (by nlinarith [h₁])

end OPH.ReciprocalSeam.EmittingBeacon
