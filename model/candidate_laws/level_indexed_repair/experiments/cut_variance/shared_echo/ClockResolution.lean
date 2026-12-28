import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-! A proposed affine comparison of two observers' local clocks on eight
events. The law is not assumed to admit this comparison. Events at the same
credit may occupy independent positions within that observer's credit bin. -/
namespace OPH.SharedEcho.Resolution

structure Dates where
  a₀ : ℝ  -- 45 launches the earlier question
  b₀ : ℝ  -- 66 hears it
  b₁ : ℝ  -- 66 sends the earlier answer
  a₁ : ℝ  -- 45 hears it
  a₂ : ℝ  -- 45 launches the later question
  b₂ : ℝ  -- 66 hears it
  b₃ : ℝ  -- 66 sends the later answer
  a₃ : ℝ  -- 45 hears it

/-- Local zero b is the lower edge of this instrument's chosen reference
credit. Shifting each home's credit origin is absorbed by its own b. -/
def InBin (b gain width : ℝ) (credits : Nat) (t : ℝ) : Prop :=
  b + gain*credits ≤ t ∧ t ≤ b + gain*(credits+width)

/-- A uses offsets from its credit 1909, B from its own credit 1945. -/
structure Boxes (d : Dates) (a b u v w : ℝ) : Prop where
  a₀ : InBin a u w 0 d.a₀
  a₁ : InBin a u w 1 d.a₁
  a₂ : InBin a u w 2 d.a₂
  a₃ : InBin a u w 3 d.a₃
  b₀ : InBin b v w 0 d.b₀
  b₁ : InBin b v w 0 d.b₁
  b₂ : InBin b v w 1 d.b₂
  b₃ : InBin b v w 3 d.b₃

structure Flights (d : Dates) : Prop where
  oldOut : d.a₀ ≤ d.b₀
  oldHandle : d.b₀ ≤ d.b₁
  oldBack : d.b₁ ≤ d.a₁
  nextOut : d.a₂ ≤ d.b₂
  nextHandle : d.b₂ ≤ d.b₃
  nextBack : d.b₃ ≤ d.a₃

/-- Eliminating the independent clock offsets yields two inequalities.
The same outbound flight appears in both slacks. -/
theorem rate_bounds {d : Dates} {a b u v w : ℝ}
    (B : Boxes d a b u v w) :
    (1-w)*u + (d.a₁-d.b₁) + (d.b₂-d.a₂) ≤ (1+w)*v ∧
    (2-w)*v + (d.b₂-d.a₂) + (d.a₃-d.b₃) ≤ (1+w)*u := by
  have A1 := B.a₁.2
  have A2 := B.a₂.1
  have A3 := B.a₃.2
  have B1 := B.b₁.1
  have B2 := B.b₂.2
  have B3 := B.b₃.1
  norm_num at A1 A2 A3 B1 B2 B3
  constructor <;> linarith

private theorem factors {d : Dates} {a b u v w : ℝ}
    (B : Boxes d a b u v w) (F : Flights d) :
    (1-w)*u ≤ (1+w)*v ∧ (2-w)*v ≤ (1+w)*u := by
  obtain ⟨p,q⟩ := rate_bounds B
  constructor <;> linarith [F.oldBack,F.nextOut,F.nextBack]

/-- This real-time embedding requires a bin at least one fifth of a tick
wide, whatever the two positive affine clock gains and offsets. -/
theorem minimum_width {d : Dates} {a b u v w : ℝ} (hu : 0<u) (_hv : 0<v)
    (hw : 0≤w) (hw' : w<1) (B : Boxes d a b u v w) (F : Flights d) :
    1/5 ≤ w := by
  obtain ⟨p,q⟩ := factors B F
  have p' := mul_le_mul_of_nonneg_left p (show 0 ≤ 2-w by linarith)
  have q' := mul_le_mul_of_nonneg_left q (show 0 ≤ 1+w by linarith)
  by_contra! small
  nlinarith [mul_pos hu (show 0<1-5*w by linarith)]

/-- Equality forces these three flight durations to vanish. Strict positivity
on any one of them excludes one fifth. The first outward flight may be positive. -/
theorem strict_width {d : Dates} {a b u v w : ℝ} (hu : 0<u) (hv : 0<v)
    (hw : 0≤w) (hw' : w<1) (B : Boxes d a b u v w) (F : Flights d)
    (travel : d.b₁ < d.a₁ ∨ d.a₂ < d.b₂ ∨ d.b₃ < d.a₃) :
    1/5 < w := by
  apply lt_of_le_of_ne (minimum_width hu hv hw hw' B F)
  intro endpoint
  subst w
  obtain ⟨p,q⟩ := rate_bounds B
  rcases travel with h | h | h <;> linarith [F.oldBack,F.nextOut,F.nextBack]

/-- A witness for precisely these eight dated events and their paid order.
Both local clocks have positive rates. Earlier outbound travel is positive. -/
theorem sharp :
    ∃ d : Dates, Boxes d 0 (6/5) 1 (2/3) (1/5) ∧
      Flights d ∧ d.a₁ < d.a₂ ∧ d.b₁ < d.b₂ ∧ d.a₀ < d.b₀ := by
  refine ⟨⟨0,6/5,6/5,6/5,2,2,16/5,16/5⟩, ?_⟩
  constructor
  · constructor <;> norm_num [InBin]
  · refine ⟨?_, ?_, ?_, ?_⟩
    · constructor <;> norm_num
    all_goals norm_num

/-- Further ticket 640 goes from 45's credit 1914 to 66's credit 1949.
Offsets continue from each observer's own origin (1909 or 1945). -/
structure Extension (d : Dates) (a b u v w a₄ b₄ : ℝ) : Prop where
  at45 : InBin a u w 5 a₄
  at66 : InBin b v w 4 b₄
  sentAfter : d.a₃ ≤ a₄
  receivedAfter : d.b₃ ≤ b₄
  flight : a₄ ≤ b₄

/-- The outbound 640 and return 651 give the interchanged rate inequality
for the longer prefix. Adding the two inequalities retains the three
constraining flight times, counting 651's return on both sides. -/
theorem extended_slack {d : Dates} {a b u v w a₄ b₄ : ℝ}
    (B : Boxes d a b u v w) (E : Extension d a b u v w a₄ b₄) :
    (2-w)*(u+v) + (d.b₂-d.a₂) + 2*(d.a₃-d.b₃) + (b₄-a₄) ≤ (1+w)*(u+v) := by
  have p := (rate_bounds B).2
  have a4 := E.at45.1
  have b4 := E.at66.2
  have a3 := B.a₃.2
  have b3 := B.b₃.1
  norm_num at a4 b4 a3 b3
  linarith

theorem extended_minimum {d : Dates} {a b u v w a₄ b₄ : ℝ} (hu : 0<u) (hv : 0<v)
    (B : Boxes d a b u v w) (F : Flights d) (E : Extension d a b u v w a₄ b₄) :
    1/2 ≤ w := by
  have p := extended_slack B E
  by_contra! small
  nlinarith [mul_pos (add_pos hu hv) (show 0<1-2*w by linarith),
    F.nextOut, F.nextBack, E.flight]

/-- Strictly positive flight on 639 outward, 651 back, or 640 outward
rules out the endpoint. Earlier echo flight times need not vanish. -/
theorem extended_strict {d : Dates} {a b u v w a₄ b₄ : ℝ} (hu : 0<u) (hv : 0<v)
    (B : Boxes d a b u v w) (F : Flights d) (E : Extension d a b u v w a₄ b₄)
    (travel : d.a₂ < d.b₂ ∨ d.b₃ < d.a₃ ∨ a₄ < b₄) : 1/2 < w := by
  apply lt_of_le_of_ne (extended_minimum hu hv B F E)
  intro endpoint
  subst w
  have p := extended_slack B E
  rcases travel with h | h | h <;> linarith [F.nextOut, F.nextBack, E.flight]

/-- Exact weak-causality witness for the extended ten events. -/
theorem extended_sharp :
    ∃ d : Dates, Boxes d 0 (1/2) 1 1 (1/2) ∧ Flights d ∧
      Extension d 0 (1/2) 1 1 (1/2) 5 5 ∧ d.a₁ < d.a₂ ∧ d.b₁ < d.b₂ := by
  refine ⟨⟨0,1/2,1/2,1,2,2,7/2,7/2⟩, ?_⟩
  constructor
  · constructor <;> norm_num [InBin]
  · refine ⟨?_, ?_, ?_, ?_⟩
    · constructor <;> norm_num
    · constructor <;> norm_num [InBin]
    all_goals norm_num

end OPH.SharedEcho.Resolution
