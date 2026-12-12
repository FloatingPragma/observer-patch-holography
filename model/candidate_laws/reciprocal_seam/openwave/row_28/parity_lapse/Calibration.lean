import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring

/-! Static supported clocks. The source change, qualification of clocks,
    and interpretation of areas as spherical areas remain hypotheses. -/
namespace ParityLapse

/-- Three equally spaced mass settings eliminate an unknown detector gain. -/
theorem recover (p t c a b d : ℝ)
    (h0 : a*p = c*t) (h1 : b*(p-1) = c*(t-1))
    (h2 : d*(p-2) = c*(t-2)) :
    p*(d-2*b+a) = 2*(d-b) ∧ c = p*a-(p-1)*b := by
  constructor <;> linarith

/-- A vanishing second difference also forces both first differences to vanish. -/
theorem singular (p a b d : ℝ) (h : p*(d-2*b+a) = 2*(d-b))
    (hs : d-2*b+a = 0) : d=b ∧ b=a := by
  rw [hs] at h
  constructor <;> linarith

/-- The two radial differences eliminate the unknown mass step k. -/
theorem eliminate (u v a b k l : ℝ)
    (hu : k*u = 1-l*a) (hv : k*v = 1-l*b) :
    k*(b*u-a*v) = b-a ∧ l*(b*u-a*v) = u-v := by
  constructor
  · linear_combination b*hu - a*hv
  · linear_combination u*hv - v*hu

def potential (x l m : ℝ) : ℝ := x-l*x^3-2*m

/-- Equal clock ratios for two settings imply equal potentials at fixed gain. -/
theorem flat (u v k : ℝ) (hk : k ≠ 0) (h : (u-k)*v = (v-k)*u) : u=v := by
  apply mul_left_cancel₀ hk
  linarith

theorem slope (x y l m : ℝ)
    (h : potential x l m = potential y l m) (hxy : x < y) :
    l*(x^2+x*y+y^2) = 1 := by
  apply mul_left_cancel₀ (sub_ne_zero.mpr hxy.ne)
  unfold potential at h
  linear_combination -h

/-- Even without a calibrated radius scale, three distinct positive
    stationary radii cannot all give fixed ratios for a nonzero mass step. -/
theorem no_plateau (x y z l m : ℝ) (hx : 0 < x) (hxy : x < y) (hyz : y < z)
    (h : potential x l m = potential y l m)
    (g : potential y l m = potential z l m) : False := by
  have a := slope x y l m h hxy
  have b := slope y z l m g hyz
  have hl : l ≠ 0 := by
    intro e
    rw [e] at a
    linarith
  have eq := mul_left_cancel₀ hl (a.trans b.symm)
  have p : 0 < (z-x)*(z+x+y) := mul_pos (by linarith) (by linarith)
  linarith

end ParityLapse
