import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

/-! Parallax controls on the two Level 202 receiver lines. All clock
conversions in these statements are test hypotheses. -/
namespace V5Common.Parallax

/-- On a reversible, additive line, sender-only nonlinear conversions
and target-specific fixed delays force the latter to repeat by parity. -/
theorem same_parity (f g h u v w r t z y b c d : ℝ)
    (il : u = f+b) (li : u = g+c)
    (ir : v = f+d) (ri : v = h+c)
    (ll : w = g+z) (rr : r = h+y)
    (left : w+u = t+z) (right : v+r = t+y) :
    b=d := by
  linarith

theorem common_target {r0 r1 r2 r3 m n t a b c d err : ℝ}
    (geometry : r3-r1 ≤ 2*(r2-r0))
    (start : t+a-err ≤ r0) (inner : r1 ≤ m+b+err)
    (middle : r2 ≤ t+c+err)
    (finish : n+d-err ≤ r3)
    (even : c ≤ a+2*err) (odd : b ≤ d+2*err)
    : n-m ≤ 12*err := by
  linarith

/-- Let r0,r2,r4 be three target distances on the outward half.
The intermediate marker port is used on both independent calibration
lines. The comparisons bound the unknown differences of target delays. -/
theorem ports {r0 r2 r4 m n b0 b2 b4 t err : ℝ}
    (geometry : r4-r2 ≤ 3*(r2-r0))
    (start : m+b0-err ≤ r0) (middle : r2 ≤ m+b2+err)
    (finish : n+b4-err ≤ r4)
    (near1 : t+b2-err ≤ t+b0+err)
    (far1 : b2 ≤ b4+4*err) :
    n-m ≤ 18*err := by
  linarith

/-- The inner reference has nominal radius two. The flat relation
for the endpoint distances would require a squared sum of sixteen. -/
theorem flat_sum (m d r s : ℝ)
    (a : r = m+d+4) (b : s = m-d+4) :
    r+s=2*m+8 := by
  linarith

end V5Common.Parallax
