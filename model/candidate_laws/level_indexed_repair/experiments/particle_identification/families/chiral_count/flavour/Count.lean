import Mathlib.Tactic

/-! # Residual colour and ordinary charged singlets

Conditional count on active left Weyl multiplets in the orientation of three
already established (3,2)_{1/6}. Remaining coloured fields are weak singlets.
Use the usual SU(3) highest weights and fundamental Dynkin index 1/2.
The index budget and the two anomaly sums below must refer to the same roster.
No source, flavour multiplicity, measured running or anomaly saturation
is established by this arithmetic.
-/

namespace OPH.LevelIndexedRepair.FlavourCount

/-- Twenty-four times twice the SU(3) Dynkin index, using the Weyl dimension
and quadratic Casimir formulas. No natural-number division is necessary. -/
def indexNumerator (p q : ℕ) : ℕ :=
  (p + 1) * (q + 1) * (p + q + 2) * (p*p + p*q + q*q + 3*p + 3*q)

private theorem large_label (p q : ℕ) (hp : 3 ≤ p) :
    360 ≤ indexNumerator p q := by
  have h₁ : 4 ≤ p + 1 := by omega
  have h₂ : 1 ≤ q + 1 := by omega
  have h₃ : 5 ≤ p + q + 2 := by omega
  have h₄ : 3*3 ≤ p*p := Nat.mul_le_mul hp hp
  have h₅ : 18 ≤ p*p + p*q + q*q + 3*p + 3*q := by omega
  exact Nat.mul_le_mul (Nat.mul_le_mul (Nat.mul_le_mul h₁ h₂) h₃) h₅

/-- Only 1, 3, bar3, 6, bar6 or 8 fit even once under 2 I_c < 7. -/
theorem colour_labels (p q : ℕ) (budget : indexNumerator p q < 24*7) :
    (p, q) = (0, 0) ∨ (p, q) = (1, 0) ∨ (p, q) = (0, 1) ∨
    (p, q) = (2, 0) ∨ (p, q) = (0, 2) ∨ (p, q) = (1, 1) := by
  have symm : indexNumerator p q = indexNumerator q p := by unfold indexNumerator; ring
  have hp : p ≤ 2 := by by_contra! h; have := large_label p q h; omega
  have hq : q ≤ 2 := by by_contra! h; have := large_label q p h; omega
  interval_cases p <;> interval_cases q <;> norm_num [indexNumerator] at *

/-- f,a,s,b,o count 3, bar3, 6, bar6, 8. Their twice-indices are 1,1,5,5,6;
their cubic colour anomalies are +1,-1,+7,-7,0. The three quark doublets
already contribute +6. Other colourless fields have zero in both traces. -/
theorem residual_colour (f a s b o : ℕ)
    (budget : f + a + 5*s + 5*b + 6*o < 7)
    (cubic : f + 7*s + 6 = a + 7*b) :
    (f = 0 ∧ a = 6 ∧ s = 0 ∧ b = 0 ∧ o = 0) ∨
    (f = 1 ∧ a = 0 ∧ s = 0 ∧ b = 1 ∧ o = 0) := by
  omega

theorem antitriplet_witness (f a s b o : ℕ)
    (budget : f + a + 5*s + 5*b + 6*o < 7)
    (cubic : f + 7*s + 6 = a + 7*b) (witness : 0 < a) :
    f = 0 ∧ a = 6 ∧ s = 0 ∧ b = 0 ∧ o = 0 := by
  rcases residual_colour f a s b o budget cubic with h | h
  · exact h
  · omega

private theorem unit_gap (q : ℤ) : q = 0 ∨ q = 1 ∨ 2 ≤ q*q - q := by
  by_cases h : q < 0
  · have h₁ : q+1 ≤ 0 := by omega
    have h₂ : q-2 ≤ 0 := by omega
    have := mul_nonneg_of_nonpos_of_nonpos h₁ h₂
    right; right; nlinarith
  · by_cases k : 2 ≤ q
    · have h₁ : 0 ≤ q+1 := by omega
      have h₂ : 0 ≤ q-2 := by omega
      have := mul_nonneg h₁ h₂
      right; right; nlinarith
    · omega

private def excess (charges : List ℤ) : ℤ :=
  (charges.map (fun q => q*q)).sum - charges.sum

private theorem excess_cons (q : ℤ) (qs : List ℤ) :
    excess (q :: qs) = q*q-q + excess qs := by simp [excess]; ring

private theorem excess_nonneg (qs : List ℤ) : 0 ≤ excess qs := by
  induction qs with
  | nil => simp [excess]
  | cons q qs ih =>
    rw [excess_cons]
    rcases unit_gap q with rfl | rfl | h <;> omega

private theorem small_excess (qs : List ℤ) (h : excess qs < 2) :
    (∀ q ∈ qs, q = 0 ∨ q = 1) ∧ qs.sum = (qs.count 1 : ℤ) := by
  induction qs with
  | nil => simp
  | cons q qs ih =>
    rw [excess_cons] at h
    have positive := excess_nonneg qs
    rcases unit_gap q with rfl | rfl | gap
    · have tail := ih (by omega)
      simpa [List.count_cons] using tail
    · have tail := ih (by omega)
      constructor
      · simpa using tail.1
      · simp [tail.2, add_comm]
    · omega

/-- On the ordinary colour and weak branch gravity fixes sum Y=3, and the
remaining strict square budget is sum Y²<5. Neutral singlets remain arbitrary. -/
theorem ordinary_singlets (qs : List ℤ) (gravity : qs.sum = 3)
    (budget : (qs.map (fun q => q*q)).sum < 5) :
    qs.count 1 = 3 ∧ ∀ q ∈ qs, q = 0 ∨ q = 1 := by
  have bound : excess qs < 2 := by unfold excess; omega
  obtain ⟨charges, count⟩ := small_excess qs bound
  exact ⟨by omega, charges⟩

end OPH.LevelIndexedRepair.FlavourCount
