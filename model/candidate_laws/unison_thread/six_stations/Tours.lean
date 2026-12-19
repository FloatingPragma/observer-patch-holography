import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-!
One-clock comparisons. The lengths are in the anchor's own time units.
Topology supplies an intersecting pair of independent arcs in K₃,₃.
These lemmas prove the metric and measurement implications. The drawing
argument is in README.md. No measured times are assumed here.
-/

namespace Thread.SixStations

def E (d x y base error : ℝ) := d + x + y + base + error

theorem outAndBack (a w c e : ℝ) :
    a + w + a + c + e = E a 0 (a+w) c e := by
  unfold E
  linarith

theorem triangular (a b w z d c e : ℝ) :
    a + w + d + z + b + c + e = E d (a+w) (b+z) c e := by
  unfold E
  linarith

/-- If the shortest A–C and B–D arcs intersect, the within-group sum
can exceed that cross sum by at most the four individual allowances.
The biases x,y,z,w and common base are arbitrary. -/
theorem crossing {ab cd ac bd a b c d : ℝ}
    (via₁ : ac = a + c) (via₂ : bd = b + d)
    (short₁ : ab ≤ a + b) (short₂ : cd ≤ c + d)
    (x y z w base : ℝ) {e f g h r s t u : ℝ}
    (he : e ≤ r) (hf : f ≤ s) (hg : -g ≤ t) (hh : -h ≤ u) :
    E ab x y base e + E cd z w base f -
      (E ac x z base g + E bd y w base h) ≤ r + s + t + u := by
  unfold E
  linarith

/-- For the first four of five marks, let AB + CD be maximal among
the three pairing sums. Insert a crossing of AB and CD without any
shortcut. The four witnesses are the lengths from A,B,C,D to that
new vertex. Only triangle inequalities and maximality are used. -/
theorem planarize {ab cd ac ad bc bd : ℝ}
    (m₁ : ac + bd ≤ ab + cd) (m₂ : ad + bc ≤ ab + cd)
    (h₁ : cd ≤ ac + ad) (h₂ : ac ≤ ad + cd) (h₃ : ad ≤ ac + cd)
    (h₄ : ad ≤ ab + bd) :
    ∃ a b c d : ℝ, 0 ≤ a ∧ 0 ≤ b ∧ 0 ≤ c ∧ 0 ≤ d ∧
      a + b = ab ∧ c + d = cd ∧ ac ≤ a + c ∧ ad ≤ a + d ∧
      bc ≤ b + c ∧ bd ≤ b + d := by
  let a := (ac + ad - cd) / 2
  let c := ac - a
  refine ⟨a, ab-a, c, cd-c, ?_⟩
  dsimp [a,c]
  constructor <;> repeat' first | constructor | linarith

assert_no_sorry outAndBack
assert_no_sorry triangular
assert_no_sorry crossing
assert_no_sorry planarize

end Thread.SixStations
