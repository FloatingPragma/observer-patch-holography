import Mathlib.Tactic

/-! Three-dimensional, shape-preserving cell of freely tracked observers.
    The two premises identify spatial information density and shape independently. -/
namespace OPH.ReciprocalSeam.ConsensusVolume

theorem range_cube_ratio {n₀ n₁ v₀ v₁ ρ₀ ρ₁ d₀ d₁ shape : ℝ}
    (hρ₀ : 0 < ρ₀) (hρ₁ : 0 < ρ₁) (hs : 0 < shape) (hd : 0 < d₀)
    (count₀ : n₀ = ρ₀ * v₀) (count₁ : n₁ = ρ₁ * v₁)
    (cell₀ : v₀ = shape * d₀^3) (cell₁ : v₁ = shape * d₁^3) :
    (d₁ / d₀)^3 = (n₁ * ρ₀) / (n₀ * ρ₁) := by
  rw [count₀, count₁, cell₀, cell₁]
  field_simp

private theorem cube_mono : StrictMono fun x : ℝ => x^3 :=
  Odd.strictMono_pow (by decide : Odd 3)

/-- Positive finite acceleration at three equally spaced proper-clock epochs. -/
theorem accelerating_iff {k a b c n : ℝ} (hk : 0 < k) (h : n = k*c^3) :
    0 < (c-b) - (b-a) ↔ k*(2*b-a)^3 < n := by
  rw [h, mul_lt_mul_iff_right₀ hk, cube_mono.lt_iff_lt]
  constructor <;> intro h' <;> linarith

/-- Linear additions of independently normalized spatial information give
    *decreasing* distance increments at equal proper-clock separations. -/
theorem equal_additions_slow {a b c : ℝ} (ha : 0 ≤ a) (hab : a < b)
    (equal : c^3 - b^3 = b^3 - a^3) : c-b < b-a := by
  have hb : 0 < b := lt_of_le_of_lt ha hab
  have hdiff : 0 < b-a := sub_pos.mpr hab
  have hn : 0 < 6*b*(b-a)^2 := by positivity
  have hc : c^3 < (2*b-a)^3 := by nlinarith [hn]
  have := cube_mono.lt_iff_lt.mp hc
  linarith

end OPH.ReciprocalSeam.ConsensusVolume
