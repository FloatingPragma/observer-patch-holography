import Mathlib

namespace OPH.MamenasVisser.RangedOpticalSteps

/-- In the new two-position aperture a positive cold shift averages the
old first location with half of the old second location. -/
noncomputable def coldStep (x : ℝ × ℝ) : ℝ × ℝ :=
  (x.1 / 2 + x.2 / 4, x.2 / 2)

/-- Iterating the cold shift gives real attenuation and a shear of the
relative amplitudes. The same map acts on both phase quadratures. -/
theorem coldStep_iterate (n : ℕ) (a b : ℝ) :
    (coldStep^[n]) (a, b) =
      ((1 / 2 : ℝ)^n * (a + (n : ℝ) * b / 2), (1 / 2 : ℝ)^n * b) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Function.iterate_succ_apply', ih]
    apply Prod.ext <;> simp [coldStep, pow_succ, Nat.cast_succ] <;> ring

/-- The unnormalized odd interference is attenuated by the same positive
factor at each accepted shift, with no extra clock phase. -/
theorem repeated_odd_read (n : ℕ) (a b c d : ℝ) :
    let t := (1 / 2 : ℝ)^n
    t * (a + (n : ℝ)*b/2) * (t*d) - t * (c + (n : ℝ)*d/2) * (t*b) =
      (1 / 4 : ℝ)^n * (a*d - c*b) := by
  dsimp only
  calc
    _ = ((1 / 2 : ℝ)^n * (1 / 2 : ℝ)^n) * (a*d - c*b) := by ring
    _ = _ := by rw [← mul_pow]; norm_num

end OPH.MamenasVisser.RangedOpticalSteps
