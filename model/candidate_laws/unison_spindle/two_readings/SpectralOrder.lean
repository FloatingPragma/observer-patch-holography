import Std

/-! Spectral order in a finite angular mode. The comparison assumes one
positive spectral measure, a common normalization and no frequency folds. -/
namespace Spindle.SpectralOrder
open Lean.Grind

variable {K : Type} [CommRing K] {ι : Type}

/-- Integrate a list of lines, with repetitions allowed. -/
def total (p f : ι → K) : List ι → K
  | [] => 0
  | i :: rest => p i * f i + total p f rest

/-- Cosine coefficients for the second decreasing probe, with x equal
to the cosine of a phase in the first half turn. -/
theorem cosine_probe (x : K) :
    64*(1+x)^7 = 1716+3003*x+2002*(2*x^2-1)+1001*(4*x^3-3*x)+
      364*(8*x^4-8*x^2+1)+91*(16*x^5-20*x^3+5*x)+
      14*(32*x^6-48*x^4+18*x^2-1)+(64*x^7-112*x^5+56*x^3-7*x) := by
  grind

variable [LE K] [LT K] [Std.IsLinearOrder K] [Std.LawfulOrderLT K] [OrderedRing K]

/-- At one line, integrate the signed differences against every other line. -/
theorem row (p f g : ι → K) (hp : ∀ i, 0 ≤ p i)
    (opposite : ∀ i j, 0 ≤ (g i-g j)*(f j-f i)) (i : ι) (ys : List ι) :
    0 ≤ g i*total p f ys + f i*total p g ys -
      (g i*f i)*total p (fun _ => 1) ys - total p (fun j => g j*f j) ys := by
  induction ys with
  | nil => simp only [total]; grind
  | cons j ys ih =>
    have h := OrderedRing.mul_nonneg (hp j) (opposite i j)
    simp only [total]
    grind

/-- A positive tilt g cannot increase the average of an oppositely
ordered probe f. Clear both denominators. -/
theorem tilt (p f g : ι → K) (hp : ∀ i, 0 ≤ p i)
    (opposite : ∀ i j, 0 ≤ (g i-g j)*(f j-f i)) (xs : List ι) :
    total p (fun i => g i*f i) xs * total p (fun _ => 1) xs ≤
      total p g xs * total p f xs := by
  induction xs with
  | nil => simp only [total]; grind
  | cons i xs ih =>
    have h := OrderedRing.mul_nonneg (hp i) (row p f g hp opposite i xs)
    simp only [total]
    grind

end Spindle.SpectralOrder
