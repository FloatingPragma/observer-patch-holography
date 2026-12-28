import Mathlib.Data.Real.Basic
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-! A held signed drive measurement can distinguish an unwrapped bilinear
response from any response periodic in the first *measured* drive. -/
namespace OPH.Counterprobe

/-- Odd in each input, at first-drive swing d and second-drive swing one. -/
noncomputable def mixed (Y : ℤ → ℤ → ℝ) (d : ℤ) : ℝ :=
  (Y d 1 - Y d (-1) - Y (-d) 1 + Y (-d) (-1)) / 4

/-- Four *equal books* suffice, for every fixed numerical reader of a book.
No linearity, monotonicity or timing calibration is required of the reader. -/
theorem anyReader {W : Type*} (book : ℤ → ℤ → W) (f : W → ℝ)
    (a : book 2 1 = book (-1) 1) (b : book 2 (-1) = book (-1) (-1))
    (c : book (-2) 1 = book 1 1) (d : book (-2) (-1) = book 1 (-1)) :
    mixed (fun u v => f (book u v)) 2 = -mixed (fun u v => f (book u v)) 1 := by
  norm_num [mixed, a, b, c, d]
  ring

/-- Three-periodic joint dependence in the first drive is completely
arbitrary. Each one-drive term can also be unbounded and nonperiodic. -/
theorem recover (Y N : ℤ → ℤ → ℝ) (A B : ℤ → ℝ) (c : ℝ)
    (law : ∀ u v, Y u v = N u v + A u + B v + c*(u:ℝ)*(v:ℝ))
    (period : ∀ u v, N (u+3) v = N u v) :
    (mixed Y 1 + mixed Y 2) / 3 = c := by
  have hp (v : ℤ) : N 2 v = N (-1) v := by simpa using period (-1) v
  have hm (v : ℤ) : N (-2) v = N 1 v := by simpa using (period (-2) v).symm
  simp only [mixed, law]
  norm_num [hp, hm]
  ring

/-- Resolution on the two observed odd contrasts propagates to the
bilinear coefficient without a fit to the periodic term. -/
theorem resolution {h₁ h₂ read₁ read₂ e₁ e₂ c : ℝ}
    (true_sum : (h₁+h₂)/3 = c)
    (first : |read₁-h₁| ≤ e₁) (second : |read₂-h₂| ≤ e₂) :
    |(read₁+read₂)/3 - c| ≤ (e₁+e₂)/3 := by
  rw [← true_sum]
  have eq : (read₁+read₂)/3 - (h₁+h₂)/3 = ((read₁-h₁)+(read₂-h₂))/3 := by ring
  rw [eq, abs_div, abs_of_pos (by norm_num : (0:ℝ)<3)]
  exact div_le_div_of_nonneg_right
    ((abs_add_le _ _).trans (add_le_add first second)) (by norm_num)

end OPH.Counterprobe
