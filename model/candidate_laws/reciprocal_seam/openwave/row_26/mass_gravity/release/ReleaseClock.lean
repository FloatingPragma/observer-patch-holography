import Mathlib.Tactic

/-! A two-station comparison on a static branch. Let z=N_B/N_A be read by
successive time stamps on a stationary signal. Let b be the tag's incoming
speed in units of the local light speed, and D the reflected frequency ratio
at its passage by B. These statements require a released probe with the
stationary energy of the stipulated local mass shell and an elastic prompt
reflection. No exterior radius or strength appears in the hypotheses. -/
namespace OPH.ReciprocalSeam.ReleaseClock

theorem drop_speed (z gamma b : ℝ)
    (conserved : z * gamma = 1)
    (localShell : gamma^2 * (1-b^2) = 1) :
    b^2 = 1-z^2 := by
  have hz : (z * gamma)^2 = 1 := by rw [conserved]; norm_num
  have h : z^2 * (gamma^2 * (1-b^2)) = (z*gamma)^2 * (1-b^2) := by ring
  rw [localShell, hz] at h
  linarith

theorem echo_closure (z b D : ℝ)
    (speed : b^2 = 1-z^2)
    (reflection : D*(1-b)=1+b) :
    z^2 * (D+1)^2 = 4*D := by
  have h : b*(D+1) = D-1 := by nlinarith [reflection]
  have h2 : (b*(D+1))^2 = (D-1)^2 := by rw [h]
  rw [mul_pow, speed] at h2
  nlinarith only [h2]

/-- A catching observer who records the incoming local momentum obtains an
independent mass comparison using the same clock ratio. -/
theorem catch_momentum (z gamma b m c p : ℝ)
    (conserved : z * gamma = 1) (localShell : gamma^2 * (1-b^2) = 1)
    (catch_read : p = m*c*gamma*b) : (z*p)^2 = (m*c)^2*(1-z^2) := by
  have hs := drop_speed z gamma b conserved localShell
  calc
    (z*p)^2 = ((z*gamma)*(m*c)*b)^2 := by rw [catch_read]; ring
    _ = (m*c)^2*(1-z^2) := by rw [conserved, one_mul, mul_pow, hs]

end OPH.ReciprocalSeam.ReleaseClock
