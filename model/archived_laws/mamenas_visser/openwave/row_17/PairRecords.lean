import Mathlib.Tactic

namespace OPH.MamenasVisser.MobilePair

/-- The three relative dimer channels at alternating centre winding. -/
@[ext] structure Relative where
  together : ℚ
  adjacent : ℚ
  separated : ℚ

def step (v : Relative) : Relative :=
  ⟨v.together / 4 - v.separated / 8, 5 * v.adjacent / 16,
    -v.together / 8 + v.separated / 16⟩

def scale (s : ℚ) (v : Relative) : Relative :=
  ⟨s * v.together, s * v.adjacent, s * v.separated⟩

theorem step_scale (s : ℚ) (v : Relative) : step (scale s v) = scale s (step v) := by
  ext <;> simp [step, scale] <;> ring

theorem step_twice (v : Relative) : step (step v) = scale (5 / 16) (step v) := by
  ext <;> simp [step, scale] <;> ring

def release : ℕ → Relative → Relative
  | 0, v => v
  | n + 1, v => step (release n v)

theorem all_stops (n : ℕ) (v : Relative) :
    release (n + 1) v = scale ((5 / 16) ^ n) (step v) := by
  induction n with
  | zero => ext <;> simp [release, scale]
  | succ n ih =>
    rw [release, ih, step_scale, step_twice, pow_succ]
    ext <;> simp [scale] <;> ring

theorem separated_read :
    let w := step ⟨0, 0, 1⟩
    w.together ^ 2 = 1 / 64 ∧ w.separated ^ 2 = 1 / 256 := by
  norm_num [step]

theorem fragmented_ceiling (c : ℝ) : ((1 + c) / 2) * ((1 - c) / 2) ≤ 1 / 4 := by
  nlinarith [sq_nonneg c]

/-- The geometric first-exit sum solves this one-step renewal equation. -/
theorem eventual_exterior {p : ℝ} (renew : p = 1 / 64 + (1 / 16) * p) : p = 1 / 60 := by
  linarith

/-- Summing both sharp comparison signs removes the two interference terms.
The physical interchange is self-adjoint and the two omitted denominators are 4. -/
theorem sum_sign_effects {A : Type*} [Ring A] (s d : A) :
    (1 + s) * d * (1 + s) + (1 - s) * d * (1 - s) = 2 * (d + s*d*s) := by
  noncomm_ring

end OPH.MamenasVisser.MobilePair
