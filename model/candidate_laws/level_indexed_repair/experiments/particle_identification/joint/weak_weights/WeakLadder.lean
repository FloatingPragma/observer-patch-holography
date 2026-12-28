import Mathlib.Tactic

/-! Population bounds for a finite unitary SU(2) representation, once the
instrument measures the specified inclusive ladder norms. At weight `m` in
spin `j`, the natural numbers `k=j-m` and `l=j+m` have no upper cutoff. -/

namespace OPH.WeakLadder

def up (k l : ℕ) := k * (l + 1)
def down (k l : ℕ) := l * (k + 1)
def doubleDown (k l : ℕ) := l * (l - 1) * (k + 1) * (k + 2)
def upper (k l : ℕ) : ℕ := if k = 0 ∧ l = 1 then 1 else 0
def singlet (k l : ℕ) : ℕ := if k = 0 ∧ l = 0 then 1 else 0

theorem upper_atom (k l : ℕ) :
    2 * down k l ≤ 2 * up k l + doubleDown k l + 2 * upper k l := by
  rcases l with _ | (_ | l)
  · simp [down]
  · cases k <;> simp [up, down, doubleDown, upper, Nat.succ_mul]
    all_goals omega
  · have factor : 2 ≤ (l + 1) * (k + 2) :=
      Nat.mul_le_mul (show 1 ≤ l + 1 by omega) (show 2 ≤ k + 2 by omega)
    have h : 2 * down k (l + 2) ≤ doubleDown k (l + 2) := by
      unfold down doubleDown
      rw [show l + 2 - 1 = l + 1 by omega]
      calc
        _ = ((l + 2) * (k + 1)) * 2 := by ring
        _ ≤ _ := Nat.mul_le_mul_left _ factor
        _ = _ := by ring
    have extra (a b c : ℕ) : b ≤ a + b + c := by omega
    exact h.trans (extra _ _ _)

theorem singlet_atom (k l : ℕ) : 1 ≤ up k l + down k l + singlet k l := by
  cases k <;> cases l <;> simp [up, down, singlet, Nat.succ_mul]
  all_goals omega

variable {ι : Type*} (s : Finset ι) (p : ι → ℝ) (k l : ι → ℕ)

noncomputable def reading (f : ℕ → ℕ → ℕ) : ℝ := ∑ i ∈ s, p i * f (k i) (l i)

/-- Apply the same theorem with `l,k` to certify the lower doublet from
down, up and double-up measurements. -/
theorem upper_bound (hp : ∀ i ∈ s, 0 ≤ p i) :
    reading s p k l down - reading s p k l up - reading s p k l doubleDown / 2 ≤
      reading s p k l upper := by
  unfold reading
  rw [Finset.sum_div, ← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib]
  apply Finset.sum_le_sum
  intro i hi
  have h : 2 * (down (k i) (l i) : ℝ) ≤ 2 * (up (k i) (l i) : ℝ) +
      (doubleDown (k i) (l i) : ℝ) + 2 * (upper (k i) (l i) : ℝ) := by
    exact_mod_cast upper_atom (k i) (l i)
  nlinarith only [mul_le_mul_of_nonneg_left h (hp i hi)]

theorem singlet_bound (hp : ∀ i ∈ s, 0 ≤ p i) (norm : ∑ i ∈ s, p i = 1) :
    1 - reading s p k l up - reading s p k l down ≤ reading s p k l singlet := by
  rw [← norm]
  unfold reading
  rw [← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib]
  apply Finset.sum_le_sum
  intro i hi
  have h : (1 : ℝ) ≤ up (k i) (l i) + (down (k i) (l i) : ℝ) + singlet (k i) (l i) := by
    exact_mod_cast singlet_atom (k i) (l i)
  nlinarith only [mul_le_mul_of_nonneg_left h (hp i hi)]

end OPH.WeakLadder
