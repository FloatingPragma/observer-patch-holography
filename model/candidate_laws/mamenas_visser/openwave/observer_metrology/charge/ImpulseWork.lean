import Mathlib

namespace OPH.MamenasVisser.ImpulseWork

/-- Opposite, known incoming momenta turn the quadratic clock into a signed impulse meter. -/
theorem work_odd (b k : ℝ) :
    (b+k)^2 - (-b+k)^2 = 4*b*k := by ring

/-- Equal-magnitude field reversals cancel an initial momentum and its background energy. -/
theorem work_even (b k : ℝ) :
    (b+k)^2 + (b-k)^2 - 2*b^2 = 2*k^2 := by ring

/-- A single host slot with occupancy probability h and an exactly shared host
    have the same signed mean. -/
theorem one_slot_mean (m h : ℝ) :
    (1-h)*m + h*(m-1) = m-h := by ring

/-- The two contacts with the same force can have different kinetic-work readings. -/
theorem one_slot_excess (m h : ℝ) :
    (1-h)*m^2 + h*(m-1)^2 - (m-h)^2 = h*(1-h) := by ring

/-- Reversing the source and the entire reference reverses the distributed response. -/
theorem conjugate_host (m a b c : ℝ) :
    (1-m)-((1-a)+(1-b)+(1-c))/3 = -(m-(a+b+c)/3) := by ring

/-- Three independent Bernoulli slots supply a binomial number of marks.
    Their energy excess over a sharp relative force is one third of the single-slot excess. -/
theorem independent_three (m h : ℝ) :
    (1-h)^3 * m^2 + 3*h*(1-h)^2*(m-1/3)^2 +
    3*h^2*(1-h)*(m-2/3)^2 + h^3*(m-1)^2 - (m-h)^2 = h*(1-h)/3 := by
  ring

/-- A blind equally probable reversal hides the signed scalar and retains the energy response. -/
theorem orientation_reversal (f : ℝ) :
    (f + (-f))/2 = 0 ∧ (f^2 + (-f)^2)/2 = f^2 := by
  constructor <;> ring

end OPH.MamenasVisser.ImpulseWork
