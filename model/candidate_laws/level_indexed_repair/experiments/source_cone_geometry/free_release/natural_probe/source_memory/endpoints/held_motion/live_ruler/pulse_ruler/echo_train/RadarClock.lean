import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace OPH.AcknowledgedRadar

/-- Echo 1 commands query 2. On the caller's uniform pilot scale, the first
and last mirror samples are strictly within their respective command/ack
intervals. The mirror advances n*s ticks between them. No individual mirror
period or one-way signal latency occurs in the hypotheses. -/
theorem mean_period_bounds {n s a b e : ℝ} (hn : 0 < n) (hs : 0 < s)
    (ab : a < b) (ba : b < a+s)
    (ae : a+n*s < e) (ea : e < a+(n+1)*s) :
    1 - 1/n < (e-b)/(n*s) ∧ (e-b)/(n*s) < 1 + 1/n := by
  have scale : 0 < n*s := mul_pos hn hs
  constructor
  · rw [lt_div_iff₀ scale]
    have eq : (1-1/n)*(n*s) = n*s-s := by field_simp
    rw [eq]
    linarith
  · rw [div_lt_iff₀ scale]
    have eq : (1+1/n)*(n*s) = n*s+s := by field_simp
    rw [eq]
    linarith

/-- Under the operational midpoint convention, an additional wait of w
mirror ticks delays the acknowledgement by w/g caller ticks. Correcting the
offset and round trip uses only the measured gain g and that wait. -/
theorem held_mirror {g x y b off w : ℝ} (hg : 0 < g)
    (prompt : b = g*((x+y)/2)+off) :
    b + w/2 - g*((x+(y+w/g))/2) = off ∧
    (y+w/g-x)-w/g = y-x := by
  constructor
  · rw [prompt]
    field_simp
    ring
  · ring

/-- Two measured translations at one rate determine the third under the
common-clock hypothesis. The third experiment checks its value. -/
theorem third_offset (h l r : ℝ) : (r-h)-(l-h) = r-l := by ring

assert_no_sorry mean_period_bounds
assert_no_sorry held_mirror
assert_no_sorry third_offset

end OPH.AcknowledgedRadar
