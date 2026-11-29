import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace OPH.EinsteinBranch.ConfirmedVisits

/-- At one clock appointment, fresh labelled emitters each supply independent
four-visit reports. The failure probability of the ordinary contact is included. -/
theorem next_emitter (p α : ℝ) (m : ℕ) :
    1-(1-α*p^4)^(m+1) = 1-(1-α*p^4)^m + (1-α*p^4)^m*(α*p^4) := by
  rw [pow_succ]
  ring

/-- A finite number of fresh contact opportunities gives at most their summed rate. -/
theorem trial_ceiling {h : ℝ} (hp : 0 ≤ h) (hq : h ≤ 1) (t : ℕ) :
    1-(1-h)^t ≤ (t:ℝ)*h := by
  induction t with
  | zero => simp
  | succ t ih =>
    have hh : (1-h)^t ≤ 1 := pow_le_one₀ (by linarith) (by linarith)
    have add := mul_le_mul_of_nonneg_right hh hp
    push_cast
    rw [pow_succ]
    linarith

/-- Applies to a finite observed return-time law or a finite truncation
with its own mean. The paper treats the infinite tail by monotone limits. -/
theorem return_ceiling {n : ℕ} (w : Fin n → ℝ) (t : Fin n → ℕ)
    {h L : ℝ} (hw : ∀ i, 0 ≤ w i) (hp : 0 ≤ h) (hq : h ≤ 1)
    (mean : (∑ i, w i * (t i : ℝ)) = L) :
    (∑ i, w i*(1-(1-h)^(t i))) ≤ L*h := by
  rw [← mean, Finset.sum_mul]
  exact Finset.sum_le_sum fun i _ => by
    simpa [mul_assoc] using mul_le_mul_of_nonneg_left (trial_ceiling hp hq (t i)) (hw i)

/-- Testing two independent emitter groups before the same fixed return is subadditive. -/
theorem joint_ceiling {u v : ℝ} (hu : u ≤ 1) (hv : v ≤ 1) :
    1-u*v ≤ (1-u)+(1-v) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hu) (sub_nonneg.mpr hv)]

/-- Characteristic equation of the two-hop, nearest-neighbour survival recurrence. -/
theorem ring_root {x : ℝ} (hx : x ≠ -1) :
    let r := (1-x)/(1+x)
    4*r = (1-x^2)*(1+2*r+r^2) := by
  dsimp
  field_simp [show 1+x ≠ 0 by intro h; apply hx; linarith]
  ring

/-- Only a successful report changes the measured joint probability, by -51/1024.
The native contact priced by the two ordinary clocks gives the stated work. -/
theorem retained_rail_work (j R : ℝ) :
    -65*((j-(51/1024)*R)-j) = (3315/1024)*R := by ring

/-- In the spherical dilute window the squared shell slope is linear in source count. -/
theorem shell_slope {r a A N α : ℝ} (hr : r ≠ 0) (h : 0 ≤ α*N) :
    (r^2*(A*Real.sqrt (α*N)*(a/r)^2))^2 = A^2*α*N*a^4 := by
  rw [show r^2*(A*Real.sqrt (α*N)*(a/r)^2) = A*a^2*Real.sqrt (α*N) by
    field_simp, mul_pow, Real.sq_sqrt h]
  ring

/-- Coefficients of the analytic support bound after integrating the saturated
interior, the inverse-square interval and the inverse-fourth-power exterior. -/
theorem integrated_envelope (D t s ell : ℝ) (hs : s ≠ 0) :
    (D+t)^3/3 + (t^3*(s-1)+D*t^2*ell+D^2*t*(1-1/s)) +
      (t^3*s+D*t^2+D^2*t/(3*s)) =
    D^3/3+(2-2/(3*s))*D^2*t+(2+ell)*D*t^2+(2*s-2/3)*t^3 := by
  field_simp
  ring

assert_no_sorry next_emitter
assert_no_sorry trial_ceiling
assert_no_sorry return_ceiling
assert_no_sorry joint_ceiling
assert_no_sorry ring_root
assert_no_sorry retained_rail_work
assert_no_sorry shell_slope
assert_no_sorry integrated_envelope
#print axioms next_emitter
#print axioms trial_ceiling
#print axioms return_ceiling
#print axioms joint_ceiling
#print axioms ring_root
#print axioms retained_rail_work
#print axioms shell_slope
#print axioms integrated_envelope

end OPH.EinsteinBranch.ConfirmedVisits
