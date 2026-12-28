import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace CrossedProbe

noncomputable section

/-- Four task readings with the two source signs crossed with the two probe signs. -/
structure Four where
  pp : ℝ
  pm : ℝ
  mp : ℝ
  mm : ℝ

def contrast (x : Four) : ℝ := x.pp - x.pm - x.mp + x.mm

def adjusted (x : Four) (sourcePlus sourceMinus probePlus probeMinus : ℝ) : Four :=
  ⟨x.pp + sourcePlus + probePlus, x.pm + sourcePlus + probeMinus,
   x.mp + sourceMinus + probePlus, x.mm + sourceMinus + probeMinus⟩

theorem adjusted_contrast (x : Four) (a b c d : ℝ) :
    contrast (adjusted x a b c d) = contrast x := by
  unfold adjusted contrast
  ring

def fits (x y : Four) (ε : ℝ) : Prop :=
  |x.pp - y.pp| ≤ ε ∧ |x.pm - y.pm| ≤ ε ∧ |x.mp - y.mp| ≤ ε ∧ |x.mm - y.mm| ≤ ε

private theorem contrast_error {x y : Four} {ε : ℝ} (h : fits x y ε) :
    |contrast x - contrast y| ≤ 4 * ε := by
  obtain ⟨a,b,c,d⟩ := h
  obtain ⟨a₁,a₂⟩ := abs_le.mp a
  obtain ⟨b₁,b₂⟩ := abs_le.mp b
  obtain ⟨c₁,c₂⟩ := abs_le.mp c
  obtain ⟨d₁,d₂⟩ := abs_le.mp d
  unfold contrast
  apply abs_le.mpr
  constructor <;> linarith

/-- Two recorded price contrasts of +2 and −2 force at least half a unit of
worst-case error for a common interaction, even with separate one-sign offsets. -/
theorem half_unit {first second model₁ model₂ : Four} {ε : ℝ}
    (h₁ : contrast first = 2) (h₂ : contrast second = -2)
    (fixed : contrast model₁ = contrast model₂)
    (a : fits first model₁ ε) (b : fits second model₂ ε) :
    (1 : ℝ) / 2 ≤ ε := by
  obtain ⟨_,upper⟩ := abs_le.mp (contrast_error a)
  obtain ⟨lower,_⟩ := abs_le.mp (contrast_error b)
  linarith

end

end CrossedProbe
