import Mathlib.Data.Matrix.Mul
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Abel
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.ClockTriangle
open Matrix

variable {Edge Face : Type} [Fintype Face]

/-- With inverse areas and the squared step absorbed into B, the
response to a booked one-interval transfer followed by its inverse
is symmetric on all transmitter and receiver indices. -/
theorem impulse (C : Matrix Edge Face ℝ) (B : Matrix Face Face ℝ)
    (h : Bᵀ=B) : (C*B*Cᵀ)ᵀ=C*B*Cᵀ := by
  rw [transpose_mul, transpose_mul, transpose_transpose, h, Matrix.mul_assoc]

variable [Fintype Edge]

/-- Eliminate magnetic flux between successive free updates. Here d and
e are the two electric increments before and after the magnetic shear. -/
theorem eliminate (A x y z d e : Matrix Edge Edge ℝ)
    (hy : y=x+d) (he : e=d-A*y) (hz : z=y+e) :
    z=y+y-A*y-x := by
  rw [hz, he, hy]
  abel

/-- Each later response stays symmetric and commutes with the first.
The statement holds independently of the ranks and areas. -/
theorem reciprocal (A : Matrix Edge Edge ℝ) (h : Aᵀ=A)
    (g : ℕ → Matrix Edge Edge ℝ) (h0 : g 0 = 0) (h1 : g 1 = A)
    (law : ∀ n, g (n+2)=g (n+1)+g (n+1)-A*g (n+1)-g n) :
    ∀ n, (g n)ᵀ=g n ∧ g n*A=A*g n := by
  have aux : ∀ n, ((g n)ᵀ=g n ∧ g n*A=A*g n) ∧
      ((g (n+1))ᵀ=g (n+1) ∧ g (n+1)*A=A*g (n+1)) := by
    intro n
    induction n with
    | zero => simp [h0,h1,h]
    | succ n ih =>
      refine ⟨ih.2, ?_⟩
      change (g (n+2))ᵀ=g (n+2) ∧ g (n+2)*A=A*g (n+2)
      rw [law n]
      constructor
      · simp only [transpose_sub,transpose_add,transpose_mul,h,ih.1.1,ih.2.1,ih.2.2]
      · simp only [Matrix.mul_sub,Matrix.sub_mul,Matrix.add_mul,Matrix.mul_add,
          Matrix.mul_assoc,ih.1.2,ih.2.2]
  exact fun n => (aux n).1

/-- Two first responses give the clock rate. One reversed first
response fixes the relative origin, conditional on equal delays. -/
theorem registration (r b d x y u v s t : ℝ) (diff : u ≠ x)
    (one : y=r*x+b+d) (two : v=r*u+b+d) (back : r*t+b=s+d) :
    (v-y)/(u-x)=r ∧ (r*(t-x)-(s-y))/2=d ∧ y-r*x-d=b := by
  have h := sub_ne_zero.mpr diff
  refine ⟨?_,?_,?_⟩
  · rw [div_eq_iff h,one,two]
    ring
  · linarith
  · linarith

/-- A one-way asymmetry can conceal a clock offset. -/
theorem ambiguity (b d e z : ℝ) :
    (b+z)+(d-z)=b+d ∧ (e+z)-(b+z)=e-b := by
  constructor <;> ring

/-- The sum of oriented half differences can be tested without clocks
of common origin. Its vanishing is precisely the ambiguity from
three choices of origin. Such a test cannot exclude a gradient. -/
theorem loop (pw wt tp : ℝ) :
    pw+wt+tp=0 ↔ ∃ w t : ℝ, pw=w ∧ wt=t-w ∧ tp = -t := by
  constructor
  · intro h
    exact ⟨pw,-tp,rfl,by linarith,by ring⟩
  · rintro ⟨w,t,rfl,rfl,rfl⟩
    ring

/-- Convert a phase difference to the other local modular parameter.
a,c are the two logarithmic population ratios. -/
theorem modular (a c u r : ℝ) (ha : a≠0) (hc : c≠0) :
    r*u/c=(r*a/c)*(u/a) := by field_simp

/-- The outward-rounded endpoint budget covers temporal modes up to
3.142 radians per P interval. No spatial frequency is used. -/
theorem phase (w e : ℝ) (hw : |w|≤3142/1000) (he : |e|≤283/100000) :
    |w*e|<89/10000 := by
  rw [abs_mul]
  have h := mul_le_mul_of_nonneg_right hw (abs_nonneg e)
  linarith

assert_no_sorry impulse
assert_no_sorry eliminate
assert_no_sorry reciprocal
assert_no_sorry registration
assert_no_sorry ambiguity
assert_no_sorry loop
assert_no_sorry modular
assert_no_sorry phase
end ReciprocalSeamV4.ClockTriangle
