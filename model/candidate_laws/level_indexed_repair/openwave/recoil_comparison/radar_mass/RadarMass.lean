import Mathlib

/-! Radar intervals on a collinear free coast and elastic reversal of a null pulse. -/

namespace OPH.RadarMass

/-- Two pulse echoes on the same radar clock, in units c = 1. Each pair
has the same propagation and turnaround offset on the indicated coast.
The displacements t and x refer to the two reflection events in the lab chart. -/
theorem echo_ratio (s r t x h p : ℝ) (hs : 0 < s) (hm : 0 < h - p)
    (send : s = t - x) (receive : r = t + x) (coast : h*x = p*t) :
    r / s = (h+p)/(h-p) := by
  apply (div_eq_div_iff hs.ne' hm.ne').mpr
  rw [send, receive]
  nlinarith

/-- The measured positive square root of the echo stretch is the target's
plus momentum divided by its rest energy, including for an approaching target. -/
theorem radar_plus (R h p m : ℝ) (hm : 0 < m) (hp : 0 < h+p) (hn : 0 < h-p)
    (shell : (h-p)*(h+p) = m^2) (echo : R = (h+p)/(h-p)) :
    Real.sqrt R = (h+p)/m := by
  have eq : R = ((h+p)/m)^2 := by
    rw [echo]
    field_simp
    linear_combination -shell
  rw [eq, Real.sqrt_sq (div_nonneg hp.le hm.le)]

theorem radar_minus (D h p m : ℝ) (hd : 0 < D) (hm : 0 < m)
    (plus : m*D = h+p) (shell : (h-p)*(h+p) = m^2) :
    m / D = h-p := by
  apply (div_eq_iff hd.ne').mpr
  rw [← plus] at shell
  apply mul_left_cancel₀ hm.ne'
  nlinarith [shell]

/-- Separate energy and signed momentum conservation; outgoing radiation is
on the antiparallel null ray. The same mass labels both free radar coasts. -/
theorem kick (m a b h₀ p₀ h₁ p₁ e f : ℝ)
    (energy : h₀ + e = h₁ + f) (momentum : p₀ + e = p₁ - f)
    (pre : m*a = h₀+p₀) (post : m*b = h₁+p₁) :
    m*(b-a) = 2*e := by linarith [pre, post]

theorem return_energy (m a b h₀ p₀ h₁ p₁ e f : ℝ) (ha : a ≠ 0) (hb : b ≠ 0)
    (energy : h₀ + e = h₁ + f) (momentum : p₀ + e = p₁ - f)
    (pre : m/a = h₀-p₀) (post : m/b = h₁-p₁) (step : m*(b-a) = 2*e) :
    f = e/(a*b) := by
  have k : m/a - m/b = 2*f := by linarith
  field_simp at k ⊢
  nlinarith [k]

/-- The beams can have different discrete menus and enrollment weights.
Only the enrolled energy sums need to agree if the weights are normalized. -/
theorem mean_kick {ι : Type*} [Fintype ι] (w E d : ι → ℝ) (m : ℝ)
    (each : ∀ i, m*d i = 2*E i) :
    m*(∑ i, w i*d i) = 2*(∑ i, w i*E i) := by
  simp only [Finset.mul_sum]
  exact Finset.sum_congr rfl (fun i _ => by linear_combination w i * each i)

theorem mass_ratio (m r a b : ℝ) (hb : b ≠ 0) (common : r*a = m*b) :
    m = r*a/b := by
  exact (eq_div_iff hb).mpr common.symm

/-- The new beam's electron and test-target increments satisfy a held
cross-product even when the absolute photon energy of neither line is known. -/
theorem transfer (m r x y u v : ℝ) (hr : r ≠ 0)
    (first : r*x = m*y) (second : r*u = m*v) : x*v = u*y := by
  apply mul_left_cancel₀ hr
  linear_combination v * first - y * second

/-- Same-mass fresh resting targets successively reverse a photon.
Measure the first stretch, forecast the second; each observer uses its own clock. -/
theorem double_reversal (m first next E F : ℝ) (hm : m ≠ 0) (hd : first ≠ 0)
    (kick₁ : m*(first-1) = 2*E) (kick₂ : m*(next-1) = 2*F)
    (outgoing : F = E/first) : next = 2-1/first := by
  rw [outgoing] at kick₂
  field_simp at kick₂ ⊢
  apply mul_left_cancel₀ hm
  linear_combination kick₂ - kick₁

end OPH.RadarMass
