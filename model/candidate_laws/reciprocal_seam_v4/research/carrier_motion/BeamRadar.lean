import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.BeamRadar

/-- Both shears are made with the same mirror sign. The second return can
    contain two reflections. Reversing the mirror cancels this term. -/
theorem demodulate (a b g x y u v : ℝ) :
    ((a+g*x+g^2*u)-(a-g*x+g^2*u)-
      (b+g*y+g^2*v)+(b-g*y+g^2*v))/4=g*((x-y)/2) := by ring

/-- Relative detector gains and the distinct mirror strengths cancel. -/
theorem crossRatio (g h f k d : ℝ) (hg : g ≠ 0) (hh : h ≠ 0)
    (hf : f ≠ 0) (hk : k ≠ 0) :
    (g*k*d)/(g*f)*((h*f)/(h*k))=d := by field_simp

/-- Last-step inversion from the four dark echo ratios. The symbols x,y,z
    are the three inverse-area factors multiplied by t. -/
theorem step (t x y z a b c d : ℝ)
    (ha : 9*a=x*(20-7*t)) (hb : 9*b=y*(20-7*t))
    (hc : c=53*x/24-t*(49*x/8+z)/9)
    (hd : d=t*(z-13*y/16)/9)
    (h : 7*(c+d)-49*a/8-13*b/16 ≠ 0) :
    (20*(c+d)-159*a/8)/(7*(c+d)-49*a/8-13*b/16)=t := by
  rw [div_eq_iff h]
  linear_combination (49*t/8-159/8)/9 * ha + (13*t/16)/9 * hb +
    (20-7*t) * hc + (20-7*t) * hd

theorem recover (t x y z a b d : ℝ)
    (ha : 9*a=x*(20-7*t)) (hb : 9*b=y*(20-7*t))
    (hd : d=t*(z-13*y/16)/9) (ht : t ≠ 0) (hf : 20-7*t ≠ 0) :
    9*a/(20-7*t)=x ∧ 9*b/(20-7*t)=y ∧ 9*d/t+13*y/16=z := by
  refine ⟨(div_eq_iff hf).mpr ha, (div_eq_iff hf).mpr hb, ?_⟩
  rw [hd]
  field_simp
  ring

/-- Both reflected paths shift by the same independently measured current.
    The dark control keeps the propagation contribution. -/
theorem response (u v t x j k : ℝ) (hu : u ≠ 0) (hv : v ≠ 0) :
    u*(1+x*(20-7*t)/9+x*j)/u - v*(1+x*(20-7*t)/9+x*k)/v =
      x*(j-k) := by
  field_simp
  ring

theorem delay (a b : ℝ) (ha : 1+a ≠ 0) (hb : 1+b ≠ 0) :
    (2+a/(1+a))-(2+b/(1+b))=(a-b)/((1+a)*(1+b)) := by
  field_simp
  ring

assert_no_sorry demodulate
assert_no_sorry crossRatio
assert_no_sorry step
assert_no_sorry recover
assert_no_sorry response
assert_no_sorry delay

end ReciprocalSeamV4.BeamRadar
