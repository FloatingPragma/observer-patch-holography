import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
Real quadratures of a matched three-position comparison.
x,y are the real and imaginary parts of the mean forward amplitude.
u,v are the corresponding parts of the reverse amplitude.
r is the positive square root of 3. The sign may be reversed.
-/
namespace ReciprocalSeam.Passive
noncomputable section

def sq (x y : ℝ) := x^2 + y^2
def mean (a b c : ℝ) := (a+b+c)/3
def spread (a b c : ℝ) := ((a-b)^2 + (b-c)^2 + (c-a)^2)/9

/-- Variation of the diagonal of the Fourier transform.
The trace part d + i e cancels. -/
theorem fourier (d e x y u v r : ℝ) (hr : r^2 = 3) :
    spread (d+x+u) (d-(x+u)/2-r*(y-v)/2) (d-(x+u)/2+r*(y-v)/2) +
    spread (e+y+v) (e-(y+v)/2+r*(x-u)/2) (e-(y+v)/2-r*(x-u)/2) =
      sq x y + sq u v := by
  unfold spread sq
  have h := congrArg (fun t : ℝ => t * ((x-u)^2+(y-v)^2) / 6) hr
  dsimp at h
  linarith only [h]

/-- Off-site matched squared amplitudes dominate the squared mean. -/
theorem mean_bound (a b c : ℝ) :
    (mean a b c)^2 ≤ mean (a^2) (b^2) (c^2) := by
  unfold mean
  linarith [sq_nonneg (a-b), sq_nonneg (b-c), sq_nonneg (c-a)]

theorem transfer (d e a b c f g h i j k l m n r : ℝ) (hr : r^2 = 3) :
    let x := mean a b c
    let y := mean f g h
    let u := mean i j k
    let v := mean l m n
    spread (d+x+u) (d-(x+u)/2-r*(y-v)/2) (d-(x+u)/2+r*(y-v)/2) +
    spread (e+y+v) (e-(y+v)/2+r*(x-u)/2) (e-(y+v)/2-r*(x-u)/2) ≤
    mean (sq a f) (sq b g) (sq c h) + mean (sq i l) (sq j m) (sq k n) := by
  dsimp only
  rw [fourier d e _ _ _ _ r hr]
  unfold sq
  have H := add_le_add (add_le_add (mean_bound a b c) (mean_bound f g h))
    (add_le_add (mean_bound i j k) (mean_bound l m n))
  unfold mean at *
  linarith only [H]

/-- Opposite outer responses and a unit middle response. -/
theorem half_turn (a b c d : ℝ) (ha : sq a b = 1) (hc : sq c d = 1) :
    spread a c (-a) + spread b d (-b) = 8/9 := by
  unfold spread
  unfold sq at ha hc
  linarith

end
end ReciprocalSeam.Passive
