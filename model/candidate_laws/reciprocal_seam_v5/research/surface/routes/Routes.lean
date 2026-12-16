import Init

/-!
Scalar part of the transfer-count induction and the two support tests.
The archive bindings, linear kernel argument and choice of norm are
given in the experiment.
-/

namespace ReciprocalSeam.SignedRoutes
open Std Lean.Grind

-- An edge in the parent changes three centred coordinates by (2,-1,-1)
-- with signs reversed on the return. The child contacts across this
-- edge are offset on the other two axes.
theorem crossing (x y z p : Int) :
    2*(x+2*p)-p - (2*x+p) = 2*p ∧
    2*(y-p)-p - (2*y-2*p) = -p ∧
    2*(z-p)+2*p - (2*z+p) = -p := by omega

-- For a signed step, changing the parity bit compensates the centring.
theorem increment (q r p d k h : Int) (a : r = q + p*(3*d-1))
    (b : 3*k = q+h) (c : p = 1-2*h) :
    3*(k+p*d) = r+(1-h) := by grind

theorem reach (start atStop limit steps : Int)
    (margin : 2*steps < limit-start) (step : atStop ≤ start + 2*steps) :
    atStop < limit := by omega

variable {F : Type} [CommRing F] [LE F] [LT F] [LawfulOrderLT F]
    [IsLinearOrder F] [OrderedRing F]

-- Values of a norm-one support at B on the three near anchors and B minus.
theorem first (a b c m : F) (ha : a ≤ 1) (hb : b ≤ 1) (hc : c ≤ 1)
    (hm : m ≤ 3727) (za : 3728-a ≤ 3727) (zb : 3728-b ≤ 3727)
    (zc : 3728-c ≤ 3727) (zm : 3728-m ≤ 1) :
    a = 1 ∧ b = 1 ∧ c = 1 ∧ m = 3727 := by grind

-- In a one-dimensional kernel the two nonzero relations are proportional.
theorem ratio (k : F) (h : 3726 = k*2) : k = 1863 := by grind

-- Evaluate the resulting vector identity at a support for X minus A1.
theorem second (a b c z m x d : F) (ha : a ≤ 1) (hc : -1 ≤ c)
    (hz : z-m ≤ 1) (hx : x ≤ 9131) (sat : x-b = 9132)
    (held : x-m ≤ d)
    (relation : m+995*a-1862*b+866*c = 1863*(z-m+a)) :
    7396 ≤ d := by grind

-- Independent triangle inequality applied after clearing the factor 1862.
theorem triangle (d : F)
    (h : 1862*9132 ≤ d + 1861*9131 + 868 + 866 + 1863) :
    7396 ≤ d := by grind

theorem three (x y z u v w : Int) (hu : u = -x+y+z)
    (hv : v = x-y+z) (hw : w = x+y-z) :
    2*x = v+w ∧ 2*y = w+u ∧ 2*z = u+v := by omega

theorem electric (p q : Int) :
    (p+q)^2 - p^2 - q^2 = 2*p*q := by grind

theorem depth (y z : Int) :
    y^2 - (y-z)*(y+z) = z^2 := by grind

-- Only one side of each of the four error bars is needed.
theorem rectangle (a b c d e : F)
    (ac : -583 - (a+c) ≤ e) (ad : (a+d) - (-3127) ≤ e)
    (bc : (b+c) - (-99) ≤ e) (bd : -531 - (b+d) ≤ e) :
    528 ≤ e := by grind

theorem range (pos neg steps z : Int) (hp : z ≤ pos) (hn : z ≤ neg)
    (total : pos + neg ≤ steps) : 2*z ≤ steps := by omega

theorem boundedWork (z d B W : F) (separation : 2*z ≤ d)
    (bound : 5*d ≤ 18*(B+W)) : 5*z ≤ 9*(B+W) := by grind

theorem split {R : Type} [CommRing R] (x y : R) :
    (x*(1-y)+(1-x)*y)^2 - 4*(x*y)*((1-x)*(1-y)) = (x-y)^2 := by grind

theorem cones (d t z : Int) (length : 2*z ≤ d) (meet : d ≤ 2*t) : z ≤ t := by omega

theorem fourth {R : Type} [CommRing R] (xx xy xz : R) (shape : xx = 3*(xy+xz))
    (one : xx = 3*xy) (two : xx = 3*xz) : xx = 0 := by grind

end ReciprocalSeam.SignedRoutes
