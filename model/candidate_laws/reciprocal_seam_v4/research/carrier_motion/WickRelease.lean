import Mathlib.Algebra.Ring.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.WickRelease

variable {R : Type} [CommRing R]

/-- The swap changes the two outward readings by precisely the respective
changes of the stock charges. -/
theorem balance (q r f : R) :
    (f+(r-q))-r=f-q ∧ -(f+(r-q))-q= -f-r := by
  constructor <;> ring

/-- The first interval measures the terminal transfer and integrated
residence with different coefficients. The local probe has diagonal two. -/
theorem local_reading (p t e : R) (h : 9*e=9*p-2*t) :
    9*(p-e)=2*t := by
  calc
    _ = 9*p-9*e := by ring
    _ = _ := by rw [h]; ring

/-- C is cosine. B is the sine times tan of the half angle. Each step
is the free shear recurrence with m=M/18. Transfer p and residence t
supply the first two readings, with the zeroth one extrapolated. -/
theorem propagation (m p t : R) (C B q : ℕ → R)
    (hc : C 0=1) (hb : B 0=0) (hc' : C 1=1-m) (hb' : B 1=m)
    (hq : q 0=p) (hq' : q 1=p-2*m*t)
    (sc : ∀ n, C (n+2)=2*(1-m)*C (n+1)-C n)
    (sb : ∀ n, B (n+2)=2*(1-m)*B (n+1)-B n)
    (sq : ∀ n, q (n+2)=2*(1-m)*q (n+1)-q n)
    (j : ℕ) : q j=p*C j+(p-2*t)*B j := by
  suffices pair : ∀ i, q i=p*C i+(p-2*t)*B i ∧
      q (i+1)=p*C (i+1)+(p-2*t)*B (i+1) from (pair j).1
  intro i
  induction i with
  | zero =>
    constructor
    · rw [hq,hc,hb]
      ring
    · rw [hq',hc',hb']
      ring
  | succ n ih =>
    refine ⟨ih.2, ?_⟩
    change q (n+2)=p*C (n+2)+(p-2*t)*B (n+2)
    rw [sq,sc,sb,ih.1,ih.2]
    ring

/-- In the second moment the two-by-two off-diagonal part survives.
These are the real and imaginary parts of the two entries. -/
theorem transfer_variance (c s g d : R)
    (h : c^2+(g^2+d^2)*s^2=1) :
    (g*s)^4+(-d*g*s^2)^2+(g*c*s)^2=(g*s)^2 := by
  calc
    _ = (g*s)^2*(c^2+(g^2+d^2)*s^2) := by ring
    _ = _ := by rw [h,mul_one]

assert_no_sorry balance
assert_no_sorry local_reading
assert_no_sorry propagation
assert_no_sorry transfer_variance

end ReciprocalSeamV4.WickRelease
