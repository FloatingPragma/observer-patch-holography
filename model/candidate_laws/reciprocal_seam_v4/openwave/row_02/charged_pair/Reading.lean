import Init

/-!
Algebra used by the charged-pair detector. The preparations, isolation,
clock matching and the extrapolation hypothesis are separate inputs.
-/
namespace ReciprocalSeam.ChargedPair
open Lean.Grind
variable {F : Type} [CommRing F]

/-- At the two launch phases the two sign differences give the real
    and imaginary parts of a times conjugate b. The probabilities each
    have denominator four. Other outcomes score zero. -/
theorem signs (x y u v : F) :
    ((x+u)^2 + (y+v)^2) - ((x-u)^2 + (y-v)^2) = 4*(x*u + y*v) ∧
    ((x-v)^2 + (y+u)^2) - ((x+v)^2 + (y-u)^2) = 4*(y*u - x*v) := by
  constructor <;> grind

/-- An equal unit phase multiplying both alternatives leaves both
    detector quadratures unchanged, for any pair of input amplitudes. -/
theorem common_phase (x y u v a b : F) (unit : a^2 + b^2 = 1) :
    let X := a*x-b*y
    let Y := b*x+a*y
    let U := a*u-b*v
    let V := b*u+a*v
    X*U + Y*V = x*u + y*v ∧ Y*U - X*V = y*u - x*v := by
  dsimp
  constructor <;> grind

/-- On a quadratic branch the two opposite launches recover four times
    the rest intercept even with an unknown linear drift. -/
theorem moving_intercept (e d a k : F) :
    let price := fun p => e+d*p+a*p^2
    let current := fun p => d+2*a*p
    2*(price k + price (-k)) - k*(current k-current (-k)) = 4*e := by
  dsimp
  grind

/-- Consequences of the square-root hypothesis at k and 2k.
    A and B stand for the squared ratios of kick to differential speed.
    The empirical test uses positive mass and speed on the short branch. -/
theorem two_currents (m invSpeedSq k A B : F)
    (first : A = m^2 + k^2*invSpeedSq)
    (second : B = m^2 + (2*k)^2*invSpeedSq) :
    4*A-B = 3*m^2 ∧ B-A = 3*k^2*invSpeedSq := by
  rw [first, second]
  constructor <;> grind

/-- Strict odd input. The first right charge probability is half the
squared norm of (c, (r+1)t), with t² equal to the transfer rate. -/
theorem first_charge (c r t : F) (unit : c^2 + (1+r^2)*t^2 = 1) :
    c^2 + ((r+1)*t)^2 = 1 + 2*r*t^2 := by
  grind

/-- At rest the two lines have equal weight in the strict source.
For b=c+i r t and imaginary hop i t, the rest block has top
row (b²+t², -2 r t²) up to the sign of the even port. -/
theorem even_port (c r t : F) (unit : c^2 + (1+r^2)*t^2 = 1) :
    (c^2-(r*t)^2+t^2) = 1-2*r^2*t^2 ∧
    (2*r*t^2)^2 + (2*c*r*t)^2 = 1-(1-2*r^2*t^2)^2 := by
  constructor <;> grind

/-- Squared sine from the trace, with inverse curvature m. The
right side is nonnegative over the reals for every electric field. -/
theorem floor_certificate (p r m c : F) (unit : c^2 + (1+r^2)*p = 1)
    (curve : (m*p)^2 = 1-(1-2*r^2*p)^2) :
    p^2*(m^2-(2*r)^2) = p*(2*r*c)^2 := by
  grind

/-- Only the two nearest integer fields can have unit detuning index. -/
theorem field_index (f : Int) :
    f = -1 ∨ f = -2 ∨ 2*f+3 ≥ 3 ∨ 2*f+3 ≤ -3 := by
  omega

/-- The two sign rates add to half the sum of the two individual
    rates, including when the analysed rays overlap. The physical
    bound also uses that each comparison is a contraction. -/
theorem overlapping_ports (x y u v : F) :
    (x+u)^2 + (y+v)^2 + (x-u)^2 + (y-v)^2 =
      2*((x^2+y^2)+(u^2+v^2)) := by
  grind

/-- The two detector pitches integrate a cubic over a symmetric
    interval. Six times its uniform mean is 6a + 2c h². -/
theorem two_pitches (a b c d t h : F) (node : 3*t^2 = h^2) :
    let f := fun x => a + b*x + c*x^2 + d*x^3
    3*(f t + f (-t)) = 6*a + 2*c*h^2 := by
  dsimp
  rw [← node]
  grind

/-- The second difference eliminates a common price and linear drift. -/
theorem clock_difference (a b c h : F) :
    let f := fun x => a + b*x + c*x^2
    f h + f (-h) - 2*f 0 = 2*c*h^2 := by
  dsimp
  grind

/-- For a charged block with diagonal product (1-p)u and off-diagonal
    product -p u, the determinant of the contact correction apart from
    its common phase is (p - s²)u. Here s and c are the neutral turn. -/
theorem contact_det (a b d e p u i s c : F)
    (diag : a*e = (1-p)*u) (cross : b*d = -p*u)
    (imag : i^2 = -1) (turn : c^2+s^2 = 1) :
    (i*s*a)*(i*s*e) - (c*b)*(c*d) = (p-s^2)*u := by
  calc
    _ = i^2*s^2*(a*e)-c^2*(b*d) := by grind
    _ = _ := by rw [diag, cross, imag] <;> grind

/-- Splitting the physical and independent products. The coincidence
    return has the same first contact factor as the direct correction. -/
theorem two_contacts {R : Type} [Ring R] (a b h k j : R) :
    (b+k)*(a+h) - (b*a+j*h) = (b+k-j)*h + k*a := by
  grind

/-- For the unit ratio x+i y of the half-sweep eigenvalues the
    squared modulus of its square minus itself is 2(1-x). -/
theorem crossing_factor (x y : F) (unit : x^2+y^2 = 1) :
    (x^2-y^2-x)^2 + (2*x*y-y)^2 = 2*(1-x) := by
  grind

/-- Moving a lower across a rightward cut raises its flux by three.
    Alternating cuts cancel in the formation comparison. -/
theorem formation_alternation (f : F) :
    ((f+3)^2-f^2) + ((-3-f+3)^2-(-3-f)^2) = 0 := by
  grind

/-- One measured pulse term interferes with the blank. All other
    contributions cancel, even while a second transfer is possible. -/
theorem local_formation (x y u v p : F) :
    let right := fun a b => p+(x+a)^2+(y+b)^2
    right u v - right (-u) (-v) = 4*(x*u + y*v) ∧
    right v (-u) - right (-v) u = 4*(x*v - y*u) := by
  dsimp
  constructor <;> grind

/-- Reversing the field on two identical arms subtracts four single
    cut prices. The same shift results by reversing only the bridge
    when all three original fields match. -/
theorem formation_reversal (d left right : F) :
    2*d + (left-2*d) + (right-2*d) = -2*d + left + right := by
  grind

/-- Count return histories on the four-holder fork. The pair is ordered
    only to determine permutation parity. Holder 0 is the centre and
    1, 2, 3 are the leaves in order. A pulse index 4 means no pulse. -/
private def routes : List (Nat × Nat) → Nat → Nat → Nat → List (Nat × Nat)
  | [], a, b, d =>
    if (a == 0 && b == 3) || (a == 3 && b == 0) then [(d, a)] else []
  | (j, pulse) :: tail, a, b, d =>
    let hop := fun k => if k == 0 then j else if k == j then 0 else k
    let next := fun x y =>
      routes tail x y (if pulse == x || pulse == y then d+1 else d)
    if (a == 0 || b == 0) == (a == j || b == j)
    then next a b
    else next a b ++ next (hop a) (hop b)

/-- Exactly one path has degree zero, with the original order, and
    exactly one has degree three, with the exchanged order. -/
theorem fork_extremes :
    let r := routes [(1,0),(2,4),(3,4),(1,1),(2,0),(3,4),(2,4),(1,4)] 0 3 0
    r.length = 11 ∧ r.filter (·.1 == 0) = [(0,0)] ∧
    r.filter (·.1 == 3) = [(3,3)] ∧ r.all (·.1 ≤ 3) = true := by
  decide

/-- Three choices of the neutral pair. Apply to the real and
    imaginary coordinates separately and sum over a passive reference.
    With one upper these are the three swap expectations. -/
theorem three_neutral_seats (a b e : F) :
    (2*a*b + e^2) + (2*a*e + b^2) + (2*b*e + a^2) = (a+b+e)^2 := by
  grind

/-- In thirds of the positive unit charge. The other weak singles
    and the vacancies are neutral. -/
def thirds (colours doubles lowers : Nat) : Int :=
  (colours : Int) - 3*doubles - 3*lowers

/-- The 2,6,6 code word interchanges upper and lower. Its square
    contributes minus once per weak single. -/
theorem turn_parity (c d l u : Nat) :
    (thirds c d u - thirds c d l) % 6 = if (l+u)%2 = 1 then 3 else 0 := by
  unfold thirds
  split <;> omega

/-- A fixed target before and after the word excludes a minus sign.
    The tolerance on either reading is strictly less than half a charge. -/
theorem fixed_charge_even (c d l u : Nat) (target : Int)
    (before : -3 < 2*(thirds c d l-target) ∧ 2*(thirds c d l-target) < 3)
    (after : -3 < 2*(thirds c d u-target) ∧ 2*(thirds c d u-target) < 3) :
    (l+u)%2 = 0 := by
  unfold thirds at *
  omega

/-- With 2r neutral labels including the donor, there are r two-step
    returns and (r-1)^2 equal pairs on the arm. For spin j = h-1/2
    the transposition sum is j(j+1)+(2r-1)(2r-5)/4. -/
theorem donor_count (r h : F) :
    (2*h-1)*(2*h+1) + (2*r-1)*(2*r-5) +
      4*(r-(r-1)^2) = 4*h^2 := by
  grind

/-- Sum and difference at the two order ports, before normalization.
    The unchanged path sum a commutes with the phase z. -/
theorem donor_orders {R : Type} [Ring R] (a f z : R)
    (even : a*z = z*a) (odd : f*z = -(z*f)) :
    ((a+f)*z + z*(a+f) = a*z + a*z) ∧
    ((a+f)*z - z*(a+f) = f*z + f*z) := by
  rw [Semiring.right_distrib, Semiring.left_distrib, even, odd]
  grind

/-- Squared moduli in the leakage test for two unitary orders. -/
theorem order_leakage (a b : F) :
    (1-a)*(1-b) - a*b = 1-(a+b) := by
  grind

/-- Two charged contacts with the intermediate phase t on the first
    order. The unwanted outgoing amplitude vanishes. -/
theorem conditional_swap (a b h t : F) (pulse : t*a = -b) :
    h*t*a + b*h = 0 ∧ a*t*a + h*h = h*h-a*b := by
  constructor <;> grind

/-- Sum of the three squared contrasts after restricting a two-state
    code to one position and one neutral representation. The Gram
    matrix has diagonal a,b and off-diagonal x+i y. -/
theorem three_contrasts (a b x y : F) :
    (a^2+b^2-2*(x^2+y^2)) + (2*a*b+2*(x^2-y^2)) +
      (2*a*b-2*(x^2-y^2)) = (a+b)^2 + 2*(a*b-x^2-y^2) := by
  grind

/-- On a stationary charged cut, the change in right probability
    vanishes. The signed recoil r then fixes twice the incident
    transfer coherence x, with the displayed calibration factors. -/
theorem incident_transfer (c s d x y z r : F)
    (unit : c^2 + d^2 + s^2 = 1)
    (balance : s*z = 2*(d*x+c*y))
    (recoil : r = 2*s*(c*x-d*y)) :
    c*r + d*s^2*z = 2*s*(1-s^2)*x := by
  have h : d*s*(s*z) = d*s*(2*(d*x+c*y)) := by rw [balance]
  have u : 2*s*x*(c^2+d^2+s^2) = 2*s*x := by rw [unit, Semiring.mul_one]
  rw [recoil]
  grind

/-- In a constant-velocity description let a,b be the elapsed
    lengths of two intervals, and v the mean square velocity.
    Equal displacements in mean square imply this factorization. -/
theorem two_intervals (a b v : F) (same : a^2*v = b^2*v) :
    (a-b)*((a+b)*v) = 0 := by
  grind

/-- The two-cycle return determines the squared real stay coefficient
    on the refocused arm. The complex stay amplitude is x + i y. -/
theorem two_cycle_return (x y z p : F) (stay : x^2+y^2 = z^2) :
    (x^2-y^2-2*p*z)^2 + (2*x*y)^2 = (z^2+2*p*z)^2-8*p*z*x^2 := by
  have h : (x^2+y^2)^2 = (z^2)^2 := by rw [stay]
  have k : p*z*(x^2+y^2) = p*z*z^2 := by rw [stay]
  grind

/-- Eliminate the rest phase from the fourth and sixth coefficients
    of the mass shell. The reader checks the residual with intervals. -/
theorem shell_residual (e a b c : F)
    (four : 2*e*b + a^2 = 0) (six : 2*e*c + 2*a*b = 0) :
    a*(a*c-2*b^2) = 0 := by
  have h : (2*e*b+a^2)*c = 0 := by rw [four, Semiring.zero_mul]
  have k : (2*e*c+2*a*b)*b = 0 := by rw [six, Semiring.zero_mul]
  grind

end ReciprocalSeam.ChargedPair
