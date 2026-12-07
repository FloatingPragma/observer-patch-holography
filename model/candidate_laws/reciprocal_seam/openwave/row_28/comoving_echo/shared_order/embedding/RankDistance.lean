import Mathlib.Logic.Relation
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

namespace OPH.Consensus.GraphDistance

variable {E : Type*}

inductive Walk (step : E → E → Prop) : E → E → ℕ → Type _
  | nil (x) : Walk step x x 0
  | forward {x y z n} : Walk step x y n → step y z → Walk step x z (n+1)
  | reverse {x y z n} : Walk step x y n → step z y → Walk step x z (n+1)

namespace Walk

variable {step : E → E → Prop}

def back {x y n} : Walk step x y n → ℕ
  | .nil _ => 0
  | .forward w _ => w.back
  | .reverse w _ => w.back+1

theorem rank_length (rank : E → ℕ) (up : ∀ {x y}, step x y → rank y = rank x+1)
    {x y n} (w : Walk step x y n) : rank x + n = rank y + 2*w.back := by
  induction w with
  | nil => simp [back]
  | forward w edge ih => simp only [back]; have := up edge; omega
  | reverse w edge ih => simp only [back]; have := up edge; omega

theorem all_forward {x y n} (w : Walk step x y n) (h : w.back = 0) :
    Relation.ReflTransGen step x y := by
  induction w with
  | nil => exact .refl
  | forward w edge ih => exact (ih h).tail edge
  | reverse w _ _ => simp [back] at h

/-- An undirected route connecting causally unrelated vertices must spend at least
two extra moves compared with their forward rank displacement. -/
theorem detour (rank : E → ℕ) (up : ∀ {x y}, step x y → rank y = rank x+1)
    {x y n} (w : Walk step x y n) (hn : ¬ Relation.ReflTransGen step x y) :
    rank y + 2 ≤ rank x + n := by
  have h := rank_length rank up w
  have hpos : w.back ≠ 0 := fun hz => hn (all_forward w hz)
  omega

end Walk

/-- Distances and times measured in units of one cylinder length. -/
theorem ordered_margin (d s : ℝ) (positive : 1 ≤ d) (dist : s ≤ 17*d/16) :
    1/16 ≤ 9*d/8 - s := by linarith

theorem unrelated_margin (r d s : ℝ) (span : r ≤ 8) (stairs : r+2 ≤ d) (dist : d ≤ s) :
    1 ≤ s - 9*r/8 := by linarith

/-- On either outward arc, spacelike separation of antichain events
bounds the drop in their time coordinate by the increase of arc distance. -/
theorem past_cut_monotone (ta tb da db : ℝ) (space : ta - tb < db - da) :
    ta + da < tb + db := by linarith

/-- A point in a spatially ordered antichain has at most two immediate
neighbours, including when the spatial order wraps around. -/
theorem three_distinct_partners (a b c left right : E)
    (hab : a ≠ b) (hbc : b ≠ c) (hac : a ≠ c)
    (ha : a = left ∨ a = right) (hb : b = left ∨ b = right)
    (hc : c = left ∨ c = right) : False := by
  rcases ha with ha | ha <;> rcases hb with hb | hb <;> rcases hc with hc | hc <;>
    first | exact hab (ha.trans hb.symm) | exact hbc (hb.trans hc.symm) |
      exact hac (ha.trans hc.symm)

end OPH.Consensus.GraphDistance
