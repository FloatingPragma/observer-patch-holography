import Std

/-! Integer parts of the two proposed Spindle clocks.
The geometry, sign law and spectral error bounds are separate arguments. -/
namespace Spindle.Travel

/-- Stepping to consecutive Fibonacci numbers changes the norm's sign.
Here p is the numerator two places ahead of l. -/
theorem step (l p : Int) :
    (2*p-l)^2 - 3*(p-l)*(2*p-l) + (p-l)^2 = -(p^2-3*l*p+l^2) := by
  grind

/-- A batch has l low turns and nearly p high turns.
Factoring the quadratic norm controls the residual. -/
theorem factor {K : Type} [Lean.Grind.CommRing K] (l p r : K)
    (root : r*r = 3*r-1) :
    (p-l*r)*(p-l*(3-r)) = p*p-3*l*p+l*l := by
  calc
    _ = p*p-3*l*p+l*l*(3*r-r*r) := by grind
    _ = _ := by rw [root]; grind

def batches (a i j m loss : Int) := 2*(108*a+j-i)-m*loss

/-- Ages add and gate offsets cancel where two legs meet. -/
theorem append (a b i j k m n loss : Int) :
    batches a i j m loss + batches b j k n loss =
      batches (a+b) i k (m+n) loss := by
  unfold batches
  grind

theorem difference (a i j m : Int) :
    batches a i j m 1 - batches a i j m 2 = m := by
  unfold batches
  omega

/-- The measured four flights from home 271 and back have different
proper durations even though all home offsets and periods are held fixed. -/
theorem return271 (i j k : Int) :
    batches 1 i j 1 1 + batches 1 j k 2 1 + batches 1 k i 1 1 = 644 ∧
    batches 1 i j 1 2 + batches 1 j k 2 2 + batches 1 k i 1 2 = 640 := by
  unfold batches
  omega

/-- Integer checks for the pooled total variation bounds using pi < 22/7. -/
theorem margins :
    (22*10^9)^2 * 429995907338 < (7*12586269025*163742)^2 ∧
    (22*10^9)^2 * 20642 < (7*12586269025*36)^2 := by decide

end Spindle.Travel
