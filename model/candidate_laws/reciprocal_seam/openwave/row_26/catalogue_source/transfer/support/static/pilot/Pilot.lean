import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.StaticPilot
set_option autoImplicit false
open Real

/-- Two face incidences of a unit pilot, with no other activated writes. -/
theorem readGain (a b g r : ℝ) (ha : 0 < a) (hb : 0 < b)
    (read : r=1-g*(a+b)/9) : 9*(1-r)/(a+b)=g := by
  rw [div_eq_iff (ne_of_gt (add_pos ha hb)), read]
  ring

/-- First variation of a static minimum at fixed charge.
The final two terms are the pairings of the steady gradients
with the divergence-free changes of the minimizing fields. -/
theorem firstVariation (inner jump low high : ℝ)
    (l : low=0) (h : high=0) :
    (inner+jump+2*high)/36-(inner+2*low)/36=jump/36 := by
  rw [l,h]
  ring

/-- A transfer of any signed probability between equiprobable
outcomes changes the expected reference surprisal by zero. -/
theorem fair (q : ℝ) :
    q*(-log (1/2)) + (-q)*(-log (1-1/2))=0 := by
  rw [show (1:ℝ)-1/2=1/2 by norm_num]
  ring

/-- No choice of one signed second moment can give two zero slopes
for an enclosed positive differential energy at distinct positive durations. -/
theorem twoCuts (a b n m : ℝ) (ha : 0<a) (hn : 0<n) (hs : n<m)
    (inside : a*n^2-b=0) (outside : a*m^2-b=0) : False := by
  have h : n^2 < m^2 := by nlinarith
  linarith [mul_lt_mul_of_pos_left h ha]

assert_no_sorry readGain
assert_no_sorry firstVariation
assert_no_sorry fair
assert_no_sorry twoCuts
end ReciprocalSeam.StaticPilot
