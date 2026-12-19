import Std

/-! Finite identities for the signal comparison. Rational inputs here
    include the error budgets. The measurement of the moments and the
    probabilistic coverage of their bounds are separate. -/
namespace Spindle.Signal

/-- The projections onto the two endpoints have Gram entries a, b and c.
    A gain on their interpolation drops out of this score. -/
theorem cancel (a b c r g : Rat) :
    let x := g * ((1 - r) * a + r * b)
    let y := g * ((1 - r) * b + r * c)
    (1 - r) * (b*x - a*y) + r * (c*x - b*y) = 0 := by
  dsimp
  grind

/-- Each contribution already has the sign required by the difference
    between sends and between bands. Its weight is positive or zero. -/
structure Term where
  w : Rat
  d : Rat
  g : Rat
  weight : 0 ≤ w
  delay : -3 ≤ d ∧ d ≤ 3
  gain : 97/100 ≤ g ∧ g ≤ 103/100

def target (x : Term) := x.w * x.d
def reading (x : Term) := x.w * (x.g * x.d)

/-- A three percent gain error costs at most 0.09 report per term. -/
theorem single (x : Term) :
    reading x ≤ target x + (9/100) * x.w := by
  have a := x.delay
  have b := x.gain
  have aux : x.g * x.d ≤ x.d + 9/100 := by
    by_cases h : 0 ≤ x.d
    · have h' := Rat.mul_le_mul_of_nonneg_right b.2 h
      grind
    · have h' := Rat.mul_le_mul_of_nonneg_right b.1 (show 0 ≤ -x.d by grind)
      grind
  have hx := Rat.mul_le_mul_of_nonneg_left aux x.weight
  unfold reading target
  grind

theorem pooled (xs : List Term) :
    (xs.map reading).sum ≤ (xs.map target).sum + (9/100) * (xs.map Term.w).sum := by
  induction xs with
  | nil => decide +kernel
  | cons x xs ih =>
    have h := single x
    simp only [List.map_cons, List.sum_cons]
    grind

/-- If the lower measurement bound holds, the response cannot account
    for the full negative change of the decision gap. -/
theorem separate (xs : List Term) (marks : Rat)
    (mass : 3 * (xs.map Term.w).sum ≤ 28/100)
    (lower : -1894/100000 ≤ (xs.map reading).sum)
    (earlier : marks ≤ -2845/100000) :
    marks < (xs.map target).sum := by
  have h := pooled xs
  grind

/-- The mean shift can also be bounded when the gain is arbitrary.
    For either signed delay the slack is exactly a nonnegative product. -/
theorem unrestricted (g d : Rat) (hd : -3 ≤ d) :
    (2-g)*(g*d) - 3*(g-1)*(g-1) ≤ d := by
  have sq : 0 ≤ (g-1)*(g-1) := by
    by_cases h : 0 ≤ g-1
    · exact Rat.mul_nonneg h h
    · have h' : 0 ≤ 1-g := by grind
      have := Rat.mul_nonneg h' h'
      grind
  have := Rat.mul_nonneg sq (show 0 ≤ d+3 by grind)
  grind

/-- In a noise eigenvector, completing the square gives an ordinary
    normalized Gaussian after the shift. Both correction terms have
    been multiplied by twice the positive variance factor v. -/
theorem completeSquare (e r v : Rat) :
    -v*e*e + 2*v*r*e - v*(1-v)*e*e - (r-(1-v)*e)*(r-(1-v)*e)
      = -(e-r)*(e-r) := by
  grind

end Spindle.Signal
