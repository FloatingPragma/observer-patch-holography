import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-!
Thread, seam 4 as origin. A, S, T, P, R are fixed stations.
Choose S and T attaining the two minima at P. Let hX be
the optical coordinate time of label zero at X. Thus the observed
label delay from X to Y equals dXY + hX - hY.

The geometric input 'extend' expresses a property of distance
minimizers in the smooth interior. If two shortest routes through
S and T admit the same nonzero minimizing extension beyond P, then
S and T lie in some order on one minimizing prefix. Its geometric
justification and the extraction from the five experiments are
given in CORNER.md. This file proves the finite arithmetic implication.
-/

namespace Thread.Corner

/-- The reverse preparation precludes the zero-length loophole. -/
theorem separation {p r pr : ℝ} (outbound : pr + p - r = 1)
    (reverse : 0 ≤ pr + r - p) : 1 ≤ 2 * pr := by
  linarith

/-- No choice of fixed clock offsets realizes these exact label delays
    in a symmetric optical distance satisfying the extension property. -/
theorem conflict {a s t p r as' at' ap ar sp tp pr st : ℝ}
    (first : as' + a - s = 14) (second : at' + a - t = 14)
    (early : sp + s - p = 6) (late : tp + t - p = 6)
    (toP : ap + a - p = 20) (toR : ar + a - r = 21)
    (next : pr + p - r = 1) (back : 0 ≤ pr + r - p)
    (across : 1 ≤ st + s - t) (other : 1 ≤ st + t - s)
    (extend : 0 < pr → ap = as' + sp → ap = at' + tp →
      ar = ap + pr → at' = as' + st ∨ as' = at' + st) : False := by
  have lower := separation next back
  rcases extend (by linarith) (by linarith) (by linarith) (by linarith) with h | h
  · linarith
  · linarith

assert_no_sorry separation
assert_no_sorry conflict

end Thread.Corner
