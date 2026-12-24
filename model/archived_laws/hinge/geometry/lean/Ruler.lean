import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

/- Algebraic part only. Neither the statistical ruler, the bulk
   interpretation nor the independent gains are inferred by this file. -/
namespace Crossing.Hinge.Regional

theorem splitPower (x y : ℝ) :
    (x + y)^2 / 2 + (x - y)^2 / 2 = x^2 + y^2 := by ring

theorem first (a b c : ℝ) :
    ((3+a+b) - (3+b+c))^2 / 2 = (a-c)^2 / 2 := by ring

/-- Match both remote and adjacent tilts of opening sides in bits. -/
theorem selection (u v : ℝ)
    (remote : -u + v = -1)
    (adjacent : 2*v = 0) :
    u = 1 ∧ v = 0 := by constructor <;> linarith

/-- p stands for pi, m for L squared, f for Phi, z for the derivative
    of q. The stress change g is measured in the proposed physical units.
    The geometric and modular formulae are explicit hypotheses. -/
theorem residual (p m f q z g eta s a : ℝ)
    (area : a = 4*p*m*f*z)
    (bulk : s = 2*p*(4*p*m^2*q^2*f/3)*g) :
    s + eta*a = (4*p*m*f/3)*(2*p*m*q^2*g + 3*eta*z) := by
  rw [area, bulk]
  ring

/-- One gain at any radius for energy per informative trial.
    cost is the derivative of (1-q)/(2q). -/
theorem conditional_balance (p m f q z gain cost eta s a : ℝ)
    (area : a = 4*p*m*f*z)
    (bulk : s = 2*p*(4*p*m^2*q^2*f/3)*(gain*cost))
    (cost_rule : 2*q^2*cost = -z)
    (gain_rule : p*m*gain = 3*eta) :
    s + eta*a = 0 := by
  rw [residual p m f q z _ eta s a area bulk]
  have h : 2*p*m*q^2*(gain*cost) + 3*eta*z = 0 := by
    calc
      _ = (p*m*gain)*(2*q^2*cost) + 3*eta*z := by ring
      _ = 0 := by rw [gain_rule, cost_rule]; ring
  rw [h, mul_zero]

theorem two_openings (k eta : ℝ) (pos : 0 < eta)
    (fair : k*(1/2)^2 = 3*eta)
    (other : k*(3/4)^2 = 3*eta) : False := by linarith

#print axioms selection
#print axioms conditional_balance
#print axioms two_openings
end Crossing.Hinge.Regional
