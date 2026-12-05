import Mathlib

namespace OPH.OpticalVolume

/-!
Finite optical annulus algebra. The physical kernel and bounds come from
separate shared observations. Nothing here assumes a native chart or clock.
-/

structure Panel where
  lo : ℝ
  hi : ℝ
  density : ℝ

def weight (u : ℝ) (p : Panel) : ℝ := (u - p.lo)^2 - (u - p.hi)^2

def read (u : ℝ) (ps : List Panel) : ℝ :=
  (ps.map (fun p => weight u p * p.density)).sum

def rescale (a b : ℝ) (p : Panel) : Panel :=
  ⟨a * p.lo, a * p.hi, b * p.density⟩

theorem weight_nonneg (u : ℝ) (p : Panel)
    (h₁ : p.lo ≤ p.hi) (h₂ : p.hi ≤ u) : 0 ≤ weight u p := by
  unfold weight
  exact sub_nonneg.mpr (pow_le_pow_left₀ (sub_nonneg.mpr h₂) (by linarith) 2)

theorem read_mono (u : ℝ) (ps : List Panel) (b : Panel → ℝ)
    (h : ∀ p ∈ ps, p.lo ≤ p.hi ∧ p.hi ≤ u ∧ p.density ≤ b p) :
    read u ps ≤ read u (ps.map fun p => {p with density := b p}) := by
  induction ps with
  | nil => simp [read]
  | cons p tail ih =>
    have hp := h p (by simp)
    have ht := ih (fun q hq => h q (List.mem_cons_of_mem _ hq))
    have hh := mul_le_mul_of_nonneg_left hp.2.2 (weight_nonneg u p hp.1 hp.2.1)
    simpa only [read, List.map_cons, List.sum_cons] using add_le_add hh ht

theorem read_rescale (a b u : ℝ) (ps : List Panel) :
    read (a * u) (ps.map (rescale a b)) = a^2 * b * read u ps := by
  induction ps with
  | nil => simp [read]
  | cons p tail ih =>
    change weight (a * u) (rescale a b p) * (b * p.density) +
        read (a * u) (tail.map (rescale a b)) =
      a^2 * b * (weight u p * p.density + read u tail)
    rw [ih]
    simp only [weight, rescale]
    ring

theorem ratio_rescale (a b u v : ℝ) (ps qs : List Panel) (ha : 0 < a) (hb : 0 < b) :
    read (a * v) (qs.map (rescale a b)) / read (a * u) (ps.map (rescale a b))
      = read v qs / read u ps := by
  rw [read_rescale, read_rescale]
  exact mul_div_mul_left _ _ (ne_of_gt (mul_pos (pow_pos ha _) hb))

end OPH.OpticalVolume
