import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.BeamPaths

/-- Two reversed pulses remove the unknown offset and background response. -/
theorem reversal (gain background offset pulse : ℝ) :
    (gain * (background + pulse) + offset) -
    (gain * (background - pulse) + offset) = 2 * gain * pulse := by ring

/-- Ratio on faces 4 and 1. Gains at X and P and both pulse strengths cancel. -/
theorem firstShape (x p b c r s a : ℝ)
    (hx : x ≠ 0) (hp : p ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0) (hr : r ≠ 0) (hs : s ≠ 0) :
    -((x*b*(a*r))*(p*c*s) / ((p*b*r)*(x*c*(-s)))) = a := by
  field_simp

/-- The two paths from face 6 to face 0 give the factor two.
    The launch A can be a calibrated kick or an unknown source integral. -/
theorem secondShape (w t A C r s v b : ℝ)
    (hw : w ≠ 0) (ht : t ≠ 0) (ha : A ≠ 0) (hc : C ≠ 0)
    (hr : r ≠ 0) (hs : s ≠ 0) (hv : v ≠ 0) :
    ((w*A*(-v)*(r-2*b*r))*(t*C*(-s))) /
    ((t*A*s*r)*(w*C*(-v))) = 2*b - 1 := by
  field_simp
  ring

/-- Two delays break the remaining common scale ambiguity of the weights
    in write units. No absolute emitter strength is needed. -/
theorem recover (a b r s d e : ℝ)
    (hd : d=(6+3*b)*r+s) (he : e=(6+a)*r+(1-a)*s)
    (det : 7*a-3*b*(1-a) ≠ 0) :
    r=(e-(1-a)*d)/(7*a-3*b*(1-a)) := by
  rw [eq_div_iff det]
  linear_combination (1-a)*hd - he

/-- The receiver's first two nonzero signed responses to an active edge.
    J is the integrated transfer and Q the endpoint transfer. -/
theorem profile (gain kick J Q u v : ℝ)
    (hg : gain ≠ 0) (hk : kick ≠ 0) (hJ : J ≠ 0) (hu : u ≠ 0) :
    (gain*(J*v+Q*u))/(gain*J*u) - (gain*kick*v)/(gain*kick*u) = Q/J := by
  field_simp
  ring

/-- Predict the later response using the source ratio from another receiver. -/
theorem nextReading (gain kick J Q u v : ℝ)
    (hg : gain ≠ 0) (hk : kick ≠ 0) (hJ : J ≠ 0) (hu : u ≠ 0) :
    gain*J*u*(Q/J+(gain*kick*v)/(gain*kick*u)) = gain*(J*v+Q*u) := by
  field_simp
  ring

/-- Equal shear areas under one fixed conversion at matched volume cannot
    meet a nonzero required entropy response. -/
theorem areaTest (A B V W k p required : ℝ)
    (area : A=B) (volume : V=W) (signal : required ≠ 0) :
    k*(A-B)-p*(V-W) ≠ required := by
  rw [area, volume, sub_self, sub_self, mul_zero, mul_zero, sub_zero]
  exact Ne.symm signal

assert_no_sorry reversal
assert_no_sorry firstShape
assert_no_sorry secondShape
assert_no_sorry recover
assert_no_sorry profile
assert_no_sorry nextReading
assert_no_sorry areaTest


/-- Eliminate two unused neighbour weights by comparing opposite ends. -/
theorem neighbour (u v r0 r4 b : ℝ) (hb : b ≠ 0) :
    (u-r0*(1-2*b)) + b*(v-r0*(2-1/b)) = u+b*v ∧
    (u-r4*(1-b)) + b*(v-r4*(1-1/b)) = u+b*v := by
  constructor
  · field_simp
    ring
  · field_simp
    ring

theorem sideRatio (k v a f b : ℝ)
    (eq : k+b*a=v+b*f) (h : a-f ≠ 0) : b=(v-k)/(a-f) := by
  rw [eq_div_iff h]
  linear_combination eq

/-- The GI comparison at a held link combines the two contributions.
    Here r is the weight of face 1 and s is the endpoint / integral ratio. -/
theorem combined (s r b : ℝ) (hb : 1+b ≠ 0) :
    ((2+s-(6+3*b)*r)+b*(2+s-(3+40*b)*r))/(1+b) =
      2+s-((6+6*b+40*b^2)/(1+b))*r := by
  field_simp
  ring

/-- Separate the direct terminal increment at GH from its field part. -/
theorem endpoint (s r b R L : ℝ)
    (eq : R*(s-(1+b)*r)=s-(1+b)*r*L)
    (h : R-1 ≠ 0) :
    s = r*((1+b)*(R-L)/(R-1)) := by
  rw [← mul_div_assoc,eq_div_iff h]
  linear_combination eq

theorem weight (L s r c F : ℝ)
    (hL : L=2+s-F*r) (hS : s=r*c) (h : c-F ≠ 0) :
    r=(L-2)/(c-F) := by
  rw [eq_div_iff h]
  linear_combination -hL-hS

theorem stopped (L r F : ℝ) (hL : L=2+1-F*r) (h : F ≠ 0) :
    r=(3-L)/F := by
  rw [eq_div_iff h]
  linear_combination hL

theorem fourth (y v a b : ℝ) (hv : v=y-a*(1-b)) (h : 1-b ≠ 0) :
    a=(y-v)/(1-b) := by
  rw [eq_div_iff h]
  linear_combination hv

assert_no_sorry neighbour
assert_no_sorry sideRatio
assert_no_sorry combined
assert_no_sorry endpoint
assert_no_sorry weight
assert_no_sorry stopped
assert_no_sorry fourth

/-- The earlier calibrated terminal rows at A and C need no held control. -/
theorem earlier (x y u v d e : ℝ) (hu : u ≠ 0) (h : v-3*u ≠ 0)
    (hd : d=(v-3*u)*x+u*y)
    (he : e=3*u-u*(3*x+40*u)+v*(x-2*u)) :
    v=(3-40*u-y-(e-d)/u)/2 ∧ x=(d-u*y)/(v-3*u) := by
  rw [hd, he]
  constructor
  · field_simp
    ring
  · field_simp
    ring

assert_no_sorry earlier
end ReciprocalSeamV4.BeamPaths
