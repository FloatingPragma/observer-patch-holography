import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.Inertia
set_option autoImplicit false

/-- Orient the incident electric readings outwards. Conditional on the
central stock, write a,b,c for the changes of the three cross moments.
Gauss and the three diagonal tests give the hypotheses. -/
theorem trivalent (a b c : ℝ)
    (x : a+b=0) (y : a+c=0) (z : b+c=0) :
    a=0 ∧ b=0 ∧ c=0 := by
  constructor
  · linarith
  constructor <;> linarith

/-- A one-wait difference at a spoke and two controls on the rim. -/
theorem contrasts (v : ℝ) :
    (7/9)*(-v/7) = -v/9 ∧
    (4/9)*(v/12)+(7/9)*(-v/21) = 0 ∧
    (4*32/81)*(v/12)+(7*29/81)*(-v/21) = v/81 := by
  constructor
  · ring
  constructor <;> ring

/-- The stationary electric and magnetic traces and the sum of the three
spoke differences price both frequencies without requiring symmetry. -/
theorem calibration (e b r s x y a d : ℝ)
    (he : e=s+x+y) (hb : b=x+y) (hr : 3*r=y) :
    (s+a*x+d*y)/36 = (e+(a-1)*b+3*(d-a)*r)/36 := by
  rw [he,hb,←hr]
  ring

/-- Two impulses with opposite coupling and the reverse free shear. -/
theorem pointer (q e f p k : ℝ) :
    q+e-(f-k*p)-k*p = q+(e-f) := by ring

/-- A fourth port admits an invisible quadrupole under the same tests. -/
theorem four (x : ℝ) :
    let a := x
    let b := -x
    let c := (0 : ℝ)
    a+b+c=0 ∧ a+c+b=0 ∧ b+c+a=0 ∧ c+b+a=0 := by
  dsimp
  simp

/-- T and U are the trace and the sum above the diagonal of the
magnetic gain derivative. The shear comparison cancels the trace. -/
theorem shear (t u outer spokes : ℝ)
    (ho : outer=24*t) (hs : spokes=12*(t-u)) :
    (outer - 2*spokes)/1200 = u/50 := by
  linarith

/-- A conservative sign test in the same additive units. -/
theorem resolves (h a p : ℝ) (hh : 1/900 < h)
    (ha : -1/1800 ≤ a) (hp : -1/1800 ≤ p) :
    0 < h+a+p := by linarith

/-- Count bound before the finite spectral gap enumeration. -/
theorem cutoff (w z a b n : ℝ)
    (hw : w ≤ 13/10 + 6*(238/100)) (hz : n*(188/100) ≤ z)
    (hab : a-b ≤ 1/100000) (he : w+a=z+b) : n < 9 := by
  linarith

/-- Bound the ratio of successive contributions to the error. -/
theorem tailRatio (n : ℝ) (hn : 7 ≤ n) :
    (13/10+(n+1)*(238/100)+1/100000)*(18/100) ≤
      (3/100)*(n+1)*(13/10+n*(238/100)+1/100000) := by
  nlinarith [sq_nonneg (n-7)]

assert_no_sorry cutoff
assert_no_sorry tailRatio
assert_no_sorry shear
assert_no_sorry resolves
assert_no_sorry trivalent
assert_no_sorry contrasts
assert_no_sorry calibration
assert_no_sorry pointer
assert_no_sorry four
end ReciprocalSeam.Inertia
