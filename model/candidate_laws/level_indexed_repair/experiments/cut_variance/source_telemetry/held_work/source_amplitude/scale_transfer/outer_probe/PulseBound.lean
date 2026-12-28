import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.OuterProbe

/-- The two augmented histories have equal total counts at a marked aperture. -/
theorem compensated_bounds {d₀ d₁ p₀ p₁ a₀ a₁ c₀ c₁ : ℝ}
    (common : d₀ + p₀ + a₀ = d₁ + p₁ + a₁)
    (z₀ : 0 ≤ a₀) (z₁ : 0 ≤ a₁) (cap₀ : a₀ ≤ c₀) (cap₁ : a₁ ≤ c₁) :
    -c₀ ≤ (p₀-p₁)+(d₀-d₁) ∧ (p₀-p₁)+(d₀-d₁) ≤ c₁ := by
  constructor <;> linarith

/-- Independent fair source-location switches. -/
def Cube : Nat → Type
  | 0 => Unit
  | n+1 => Bool × Cube n

noncomputable def mean : (n : Nat) → (Cube n → ℝ) → ℝ
  | 0, f => f ()
  | n+1, f => (mean n (fun x => f (false,x)) + mean n (fun x => f (true,x)))/2

/-- A single relocated source can change the observed count by at most one. -/
def oneStep : (n : Nat) → (Cube n → ℝ) → Prop
  | 0, _ => True
  | n+1, f => oneStep n (fun x => f (false,x)) ∧ oneStep n (fun x => f (true,x))
      ∧ ∀ x, |f (false,x)-f (true,x)| ≤ 1

noncomputable def variance (n : Nat) (f : Cube n → ℝ) : ℝ :=
  mean n (fun x => (f x)^2) - (mean n f)^2

theorem mean_distance (n : Nat) (f g : Cube n → ℝ) (pointwise : ∀ x, |f x - g x| ≤ 1) :
    |mean n f - mean n g| ≤ 1 := by
  induction n with
  | zero => exact pointwise ()
  | succ n ih =>
    have hf := abs_le.mp (ih (fun x => f (false,x)) (fun x => g (false,x)) (fun x => pointwise (false,x)))
    have ht := abs_le.mp (ih (fun x => f (true,x)) (fun x => g (true,x)) (fun x => pointwise (true,x)))
    simp only [mean]
    exact abs_le.mpr ⟨by linarith [hf.1, ht.1], by linarith [hf.2, ht.2]⟩

theorem variance_split (n : Nat) (f : Cube (n+1) → ℝ) :
    variance (n+1) f =
      (variance n (fun x => f (false,x)) + variance n (fun x => f (true,x)))/2 +
      ((mean n (fun x => f (false,x))) - (mean n (fun x => f (true,x))))^2/4 := by
  simp only [variance, mean]
  ring

theorem source_variance_bound (n : Nat) (f : Cube n → ℝ) (bound : oneStep n f) :
    variance n f ≤ (n : ℝ)/4 := by
  induction n with
  | zero => simp [variance, mean]
  | succ n ih =>
    rcases bound with ⟨lo, hi, edge⟩
    have l := ih _ lo
    have r := ih _ hi
    have d := abs_le.mp (mean_distance n _ _ edge)
    let delta := (mean n (fun x => f (false,x))) - mean n (fun x => f (true,x))
    change -1 ≤ delta ∧ delta ≤ 1 at d
    have square : delta^2 ≤ 1 := by
      have hpos : 0 ≤ 1 + delta := by linarith [d.1]
      nlinarith [mul_nonneg (sub_nonneg.mpr d.2) hpos]
    dsimp [delta] at square
    rw [variance_split, Nat.cast_succ]
    nlinarith

end OPH.OuterProbe
