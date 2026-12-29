import Mathlib.Tactic

/-! Set c=1 and divide every energy and momentum by the incident total
energy. The outgoing projectile travels backwards with momentum magnitude q.
An independently timed common free coast gives the speed ratio r. An
independent energy measurement gives the return fraction f. -/

namespace OPH.ReturnSpeed

theorem masses {f r b m p q : ℝ} (loss : 0 < 1-f) (incoming : p ≠ 0)
    (incidentShell : p^2 = 1-b) (returnedShell : q^2 = f^2-b)
    (recoilShell : (m+1-f)^2 = m^2+(p+q)^2)
    (speed : r*q = f*p) :
    b*(r^2-f^2) = f^2*(r^2-1) ∧ m*(r-f) = f*(r+1) := by
  constructor
  · have sq := congrArg (fun x : ℝ => x^2) speed
    dsimp only at sq
    linear_combination -sq + r^2*returnedShell - f^2*incidentShell
  · have dif : (p-q)*(p+q) = (1-f)*(1+f) := by
      linear_combination incidentShell - returnedShell
    have t : 2*m*(1-f)+(1-f)^2 = (p+q)^2 := by
      linear_combination recoilShell
    have h : (1-f) * (2 * (m*(p-q)-(f*p+q))) = 0 := by
      linear_combination (p-q)*t + (p+q)*dif
    have hm : m*(p-q) = f*p+q := by
      have z := (mul_eq_zero.mp h).resolve_left (ne_of_gt loss)
      linarith only [z]
    have finish : p*(m*(r-f)-f*(r+1))=0 := by
      linear_combination r*hm + (m+1)*speed
    exact sub_eq_zero.mp ((mul_eq_zero.mp finish).resolve_left incoming)

end OPH.ReturnSpeed
