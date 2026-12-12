import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace ReciprocalSeam.ReturnBalance

/-- Signed counts include the subtraction of the compensated reference.
Vacancies have charge zero. -/
def thirds (n₁ n₂ n₃ nL nD : ℤ) : ℤ :=
  3 * (nL + nD) - (n₁ + n₂ + n₃)

/-- In units of the double, a sharp multiple of a third misses either
half-unit target by at least one sixth. -/
theorem half_margin (m : ℤ) :
    (1 : ℝ) / 6 ≤ |(m : ℝ) / 3 - 1 / 2| ∧
    (1 : ℝ) / 6 ≤ |(m : ℝ) / 3 - (-1 / 2)| := by
  have gap (k : ℤ) (sign : k = 1 ∨ k = -1) :
      (1 : ℝ) / 6 ≤ |(m : ℝ) / 3 - (k : ℝ) / 2| := by
    have h : 2 * m - 3 * k ≤ -1 ∨ 1 ≤ 2 * m - 3 * k := by omega
    rcases h with lo | hi
    · have neg : 2 * (m : ℝ) - 3 * (k : ℝ) ≤ -1 := by exact_mod_cast lo
      linarith [neg_le_abs ((m : ℝ) / 3 - (k : ℝ) / 2)]
    · have pos : 1 ≤ 2 * (m : ℝ) - 3 * (k : ℝ) := by exact_mod_cast hi
      linarith [le_abs_self ((m : ℝ) / 3 - (k : ℝ) / 2)]
  constructor
  · simpa using gap 1 (Or.inl rfl)
  · simpa using gap (-1) (Or.inr rfl)

/-- Whole-unit charge is equivalent to zero net colour count modulo three. -/
theorem whole_iff (n₁ n₂ n₃ nL nD : ℤ) :
    (∃ z : ℤ, (thirds n₁ n₂ n₃ nL nD : ℝ) / 3 = (z : ℝ)) ↔
      3 ∣ n₁ + n₂ + n₃ := by
  unfold thirds
  constructor
  · rintro ⟨z, hz⟩
    have hz' : 3 * (nL + nD) - (n₁ + n₂ + n₃) = z * 3 := by
      exact_mod_cast (div_eq_iff (by norm_num : (3 : ℝ) ≠ 0)).mp hz
    exact ⟨nL + nD - z, by omega⟩
  · rintro ⟨k, hk⟩
    refine ⟨nL + nD - k, ?_⟩
    apply (div_eq_iff (by norm_num : (3 : ℝ) ≠ 0)).mpr
    have h : 3 * (nL + nD) - (n₁ + n₂ + n₃) = (nL + nD - k) * 3 := by omega
    exact_mod_cast h

/-- The common opening and the additive identification of the cut are
hypotheses. This result concerns sharp counts, excluding branch averages. -/
theorem closed_cut (c₁ c₂ c₃ u l d q : ℝ) (n₁ n₂ n₃ nU nL nD : ℤ)
    (h₁₂ : c₁ = c₂) (h₂₃ : c₂ = c₃) (colour : 3 * c₁ = -d)
    (upper : u = 0) (lower : l = d) (unit : d ≠ 0)
    (net : q = n₁ * c₁ + n₂ * c₂ + n₃ * c₃ + nU * u + nL * l + nD * d) :
    q / d = (thirds n₁ n₂ n₃ nL nD : ℝ) / 3 ∧
    q / d ≠ 1 / 2 ∧ q / d ≠ -1 / 2 ∧
    (1 : ℝ) / 6 ≤ |q / d - 1 / 2| ∧ (1 : ℝ) / 6 ≤ |q / d - (-1 / 2)| ∧
    ((∃ z : ℤ, q / d = (z : ℝ)) ↔ 3 ∣ n₁ + n₂ + n₃) := by
  have hc : c₁ = -d / 3 := by linarith
  have value : q / d = (thirds n₁ n₂ n₃ nL nD : ℝ) / 3 := by
    apply (div_eq_iff unit).mpr
    rw [net, ← h₂₃, ← h₁₂, hc, upper, lower]
    unfold thirds
    push_cast
    ring
  obtain ⟨p, n⟩ := half_margin (thirds n₁ n₂ n₃ nL nD)
  rw [value]
  refine ⟨rfl, ?_, ?_, p, n, whole_iff n₁ n₂ n₃ nL nD⟩
  · intro h
    rw [h, sub_self, abs_zero] at p
    norm_num at p
  · intro h
    rw [h, sub_self, abs_zero] at n
    norm_num at n

/-- For two cuts exhausting one double, the two readings differ by at
least one third whenever the first is a sharp multiple of a third. -/
theorem two_cuts (a b : ℝ) (m : ℤ) (first : a = (m : ℝ) / 3)
    (exhaust : a + b = 1) : (1 : ℝ) / 3 ≤ |a - b| := by
  have gap := (half_margin m).1
  rw [← first] at gap
  rw [show a - b = 2 * (a - 1 / 2) by linarith, abs_mul,
    abs_of_pos (by norm_num : (0 : ℝ) < 2)]
  linarith

end ReciprocalSeam.ReturnBalance

#print axioms ReciprocalSeam.ReturnBalance.closed_cut
#print axioms ReciprocalSeam.ReturnBalance.two_cuts
