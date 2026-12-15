import Init

/-!
Cost of one cell with half of each neighbouring bridge.
The input to the integer bound is the one-contact spectral estimate
in gap.md. Units for the bound are 1/600 radian per count.
-/
namespace ReciprocalSeam.ChargeGap
open Lean.Grind

section
variable {F : Type} [CommRing F]

/-- Twelve times the electric change. The sign of a alternates. -/
def cost (a r : F) := a*r + r*(r-1)

/-- The three local prices, doubled to avoid fractions. In the middle
case the two orders give the mean before subtracting the level shift. -/
theorem balanced (a r : F) :
    2*cost a r + 2*cost (-a) r = 4*r*(r-1) ∧
    cost a r + cost a (r+1) + cost (-a) r + cost (-a) (r+1) = 4*r^2 ∧
    2*cost a (r+1) + cost (-a) r + cost (-a) (r+2) = 4*r*(r+1)+2 := by
  unfold cost
  constructor
  · grind
  constructor <;> grind

/-- An isolated end detuning and the shift measured on the charged comparison. -/
theorem shift (w g d : F) (square : w^2 = g^2+d^2) :
    (w-g)*(w+g) = d^2 := by grind

/-- After removal of the common phase, two end visits give the same
half trace as two successive layers at zero translation phase. -/
theorem bulk (c s g d w : F)
    (square : w^2 = g^2+d^2) (unit : c^2+w^2*s^2 = 1) :
    c^2 - d^2*s^2 - g^2*s^2 = 2*c^2 - 1 := by grind

/-- Cost of the packed word over the interior line, per two counts.
The central bridge pays minus twice the end detuning per count. -/
theorem transfer (w g d : F) :
    -(2*(-2*d)+2*(2*g+2*d-2*w)) = 2*(2*(w-g)) := by grind

/-- Two momentum readings eliminate the unknown common squared speed
times the first squared momentum. The denominator must be tested separately. -/
theorem intercept (e a b u r : F)
    (first : (e+a)^2 = e^2+u) (other : (e+b)^2 = e^2+r*u) :
    2*(r*a-b)*e = b^2-r*a^2 := by grind

/-- Two lower writes crossing the same link. -/
theorem shared (a : F) :
    (a+6)^2 - 2*(a+3)^2 + a^2 = 18 := by grind

/-- The two launch imbalances recover the lower current without
preparing its eigenvector. The squared imbalances sum to one. -/
theorem polarize (x z j : F) (unit : x^2+z^2 = 1) :
    x*(x*j) + z*(z*j) = j := by grind

/-- Eliminate the line curvature k between the two impulse slopes.
The branch of the square root is a separate calibration. -/
theorem recoil (a b k q : F)
    (first : a = k*(1+q)) (change : b-a = -4*k*(1-q^2)*q) :
    b = a*(1-2*q)^2 := by grind
end

inductive Rise where
  | flat
  | one
  | two

def step : Rise → Nat
  | .flat => 0
  | .one => 1
  | .two => 2

def bound (r : Nat) : Rise → Int
  | .flat => 100*(r : Int)*(r-1 : Int)
  | .one => 100*(r : Int)*r-50*r-1
  | .two => 100*(r : Int)*(r+1 : Int)+50

def floorBound (r : Nat) : Int := if r = 0 then 0 else if r = 1 then -1 else 48

theorem increment (r : Nat) (t : Rise) :
    floorBound (r+step t) ≤ floorBound r + bound r t := by
  have sq : (r : Int) ≤ (r : Int)*r := by
    cases r with
    | zero => decide
    | succ k =>
      have nonneg : 0 ≤ (k : Int)*k := Int.mul_nonneg (by omega) (by omega)
      grind
  cases t <;> simp [step, bound, floorBound] <;> grind

def total (r : Nat) : List Rise → Int
  | [] => 0
  | t :: ts => bound r t + total (r + step t) ts

/-- The bound applies to each half of a path of arbitrary length. -/
theorem path (r : Nat) (ts : List Rise) :
    floorBound (r + (ts.map step).sum) ≤ floorBound r + total r ts := by
  induction ts generalizing r with
  | nil => simp [total]
  | cons t ts ih =>
    have h := ih (r + step t)
    have h' := increment r t
    simp only [List.map_cons, List.sum_cons, total, ← Nat.add_assoc]
    omega

theorem multiple (ts : List Rise) (two : 2 ≤ (ts.map step).sum) :
    48 ≤ total 0 ts := by
  have h := path 0 ts
  simp [floorBound, Nat.ne_of_gt (show (ts.map step).sum > 0 by omega),
    Nat.ne_of_gt (show (ts.map step).sum > 1 by omega)] at h
  exact h

end ReciprocalSeam.ChargeGap
