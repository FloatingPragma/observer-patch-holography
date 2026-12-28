import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

namespace OPH.FirstReceipt

/-- A, B and C each launch one message. Each directed transit time
includes the handling delay along its route. Local reception offsets
are arbitrary. A and C each get both remote launches in one receipt,
while B gets C's and then A's. The oriented transit excess equals B's
own separation between the two receptions, in any common time chart. -/
theorem two_coarrivals
    (eA eB eC rA rB rC ab bc ca ba cb ac : ℝ)
    (atA : eB + ba + rA = eC + ca + rA)
    (atC : eA + ac + rC = eB + bc + rC) :
    (ab - ba) + (bc - cb) + (ca - ac) =
      (eA + ab + rB) - (eC + cb + rB) := by
  linarith

/-- Any strictly increasing assignment of dates respects B's observed
order. Fixed symmetric transit costs cannot also realize the two ties,
even with independent emission dates and receiver offsets. -/
theorem no_reciprocal_fit
    (eA eB eC rA rB rC ab bc ca : ℝ)
    (atA : eB + ab + rA = eC + ca + rA)
    (atC : eA + ca + rC = eB + bc + rC)
    (atB : eC + bc + rB < eA + ab + rB) : False := by
  linarith

end OPH.FirstReceipt
