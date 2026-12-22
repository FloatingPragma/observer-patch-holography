import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Seven path thresholds on Shuttle L3-1020040, as listed in REFIT.md.
The measured labels are premises. A chart assigns a fixed point to each
home, aligns the local clock labels and uses unit optical speed. -/

namespace Shuttle.Beacon.Station

variable {E : Type*} [NormedAddCommGroup E]

/-- The first possible arrival takes m writes in the chart. The recorded
route may take up to s additional writes. -/
def Fits (x y : E) (depart arrive s : ℕ) : Prop :=
  ∃ m : ℕ, (m : ℝ) - 1 < ‖x - y‖ ∧ ‖x - y‖ ≤ m ∧
    depart + m ≤ arrive ∧ arrive ≤ depart + m + s

theorem interval {x y : E} {depart arrive s : ℕ} (h : Fits x y depart arrive s) :
    (arrive : ℝ) - depart - 1 - s < ‖x - y‖ ∧ ‖x - y‖ ≤ (arrive : ℝ) - depart := by
  obtain ⟨m, lo, hi, fast, slow⟩ := h
  have hf : (depart : ℝ) + m ≤ arrive := by exact_mod_cast fast
  have hs : (arrive : ℝ) ≤ depart + (m : ℝ) + s := by exact_mod_cast slow
  constructor <;> linarith

/-- A = 0, B = 654, C = 572, D = 1019. Station 1204 has zero weight.
All five paths come from the initial 500 labels. -/
structure Training (a b c d : E) : Prop where
  ba : Fits b a 478 492 5
  da : Fits d a 225 230 5
  bc : Fits b c 206 214 5
  bd : Fits b d 159 164 5
  dc : Fits d c 336 350 5

/-- The two short paths can depart on different labels. The same point x
must represent the departing home on both occasions. -/
theorem upper {a c x : E} (xa : ‖x - a‖ ≤ 2) (xc : ‖x - c‖ ≤ 2) :
    ‖c - a‖ ≤ 4 := by
  have h := norm_add_le (c - x) (x - a)
  rw [sub_add_sub_cancel, norm_sub_rev c x] at h
  linarith

variable [InnerProductSpace ℝ E]

/-- With the first station translated to the origin, expand the
negative squared norm for weights (-2,-1,1,2). -/
theorem certificate (x y z : E) :
    2 * ‖x‖ ^ 2 + 2 * ‖y - z‖ ^ 2 - 4 * ‖z‖ ^ 2 - ‖x - y‖ ^ 2 -
      2 * ‖x - z‖ ^ 2 - 2 * ‖y‖ ^ 2 = -(‖x - y - z - z‖ ^ 2) := by
  simp only [norm_sub_sq_real, inner_sub_left, real_inner_self_eq_norm_sq]
  ring

theorem lowerSquared {a b c d : E} (h : Training a b c d) :
    21 < ‖c - a‖ ^ 2 := by
  have ba := (interval h.ba).1
  have da := (interval h.da).2
  have bc := (interval h.bc).2
  have bd := (interval h.bd).2
  have cd := (interval h.dc).1
  norm_num at ba da bc bd cd
  rw [norm_sub_rev d c] at cd
  have bound := (certificate (b - a) (c - a) (d - a)).le.trans
    (neg_nonpos.mpr (sq_nonneg _))
  simp only [sub_sub_sub_cancel_right] at bound
  linarith only [bound, mul_self_lt_mul_self (by norm_num) ba,
    mul_self_lt_mul_self (by norm_num) cd,
    mul_self_le_mul_self (norm_nonneg _) da, mul_self_le_mul_self (norm_nonneg _) bc,
    mul_self_le_mul_self (norm_nonneg _) bd]

theorem lower {a b c d : E} (h : Training a b c d) : Real.sqrt 21 < ‖c - a‖ := by
  simpa only [Real.sqrt_sq (norm_nonneg _)] using
    Real.sqrt_lt_sqrt (by norm_num) (lowerSquared h)

/-- Any additional waiting is allowed on the two later paths from home 242. -/
theorem excludes242 {a b c d x : E} {s t : ℕ} (h : Training a b c d)
    (xc : Fits x c 1286 1288 s) (xa : Fits x a 1475 1477 t) : False := by
  have toA := (interval xa).2
  have toC := (interval xc).2
  norm_num at toA toC
  linarith only [lowerSquared h, mul_self_le_mul_self (norm_nonneg _) (upper toA toC)]

/-- The same obstruction using the later paths from home 254. -/
theorem excludes254 {a b c d x : E} {s t : ℕ} (h : Training a b c d)
    (xc : Fits x c 906 908 s) (xa : Fits x a 1475 1477 t) : False := by
  have toA := (interval xa).2
  have toC := (interval xc).2
  norm_num at toA toC
  linarith only [lowerSquared h, mul_self_le_mul_self (norm_nonneg _) (upper toA toC)]

assert_no_sorry interval
assert_no_sorry upper
assert_no_sorry certificate
assert_no_sorry lowerSquared
assert_no_sorry lower
assert_no_sorry excludes242
assert_no_sorry excludes254
#print axioms interval
#print axioms upper
#print axioms certificate
#print axioms lowerSquared
#print axioms lower
#print axioms excludes242
#print axioms excludes254

end Shuttle.Beacon.Station
