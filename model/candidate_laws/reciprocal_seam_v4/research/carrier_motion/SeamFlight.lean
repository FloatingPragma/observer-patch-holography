import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.SeamFlight

/-- Linear interpolation reproduces the desired centre. Averaging over
additional symmetric boxes preserves this barycentric identity. -/
theorem tent (n r : ℝ) :
    (1-r)+r=1 ∧ n*(1-r)+(n+1)*r=n+r := by constructor <;> ring

theorem symm (x u : ℝ) : ((x+u)+(x-u))/2=x := by ring

/-- An unknown positive gain cancels from an exact scan. -/
theorem gain (a t g : ℝ) (ha : 0 < a) (hg : 0 < g) :
    g*(t*a)/(g*a)=t := by
  field_simp

/-- Weighted error bound for the centre even when the corrupted
tail readings have either sign. It is sufficient to know a lower
bound on the ideal mass. -/
theorem centre {ι : Type} [Fintype ι] (x y z : ι → ℝ)
    (m t e d : ℝ)
    (obs : ∑ i, x i*y i = m * ∑ i, y i)
    (ideal : ∑ i, x i*z i = t * ∑ i, z i)
    (err : ∀ i, |z i-y i| ≤ e)
    (hd : 0 < d) (floor : d ≤ ∑ i, z i) :
    |t-m| ≤ (∑ i, |x i-m| * e)/d := by
  have eq : (t-m)*(∑ i, z i) = ∑ i, (x i-m)*(z i-y i) := by
    simp only [sub_mul,mul_sub,Finset.sum_sub_distrib,← Finset.mul_sum]
    rw [obs,ideal]
    ring
  apply (le_div_iff₀ hd).mpr
  calc
    _ ≤ |t-m| *(∑ i,z i) := mul_le_mul_of_nonneg_left floor (abs_nonneg _)
    _ = |∑ i, (x i-m)*(z i-y i)| := by
      rw [← eq, abs_mul, abs_of_pos (hd.trans_le floor)]
    _ ≤ ∑ i, |(x i-m)*(z i-y i)| := Finset.abs_sum_le_sum_abs ..
    _ ≤ _ := by
      apply Finset.sum_le_sum
      intro i _
      rw [abs_mul]
      exact mul_le_mul_of_nonneg_left (err i) (abs_nonneg _)

/-- The gain of each direction was already removed separately.
Reciprocity is essential to the clock inference. -/
theorem reciprocal (r d : ℝ) :
    ((r+d)+(r-d))/2=r ∧ ((r+d)-(r-d))/2=d := by
  constructor <;> ring

theorem ambiguity (r s d k : ℝ) :
    (r+k)+(d-k)=r+d ∧ (s-k)-(d-k)=s-d := by
  constructor <;> ring

theorem geometry (p a b : ℝ) :
    (p^2+(a+b)^2)-(p^2+(a-b)^2)=4*a*b := by ring

/-- Discrete moments of the local transverse impulse. The three
terms are the pulse and its first two derivatives. -/
theorem oneWay (r h d : ℝ) :
    (r+d) - r = d ∧
    3*(h^2+d^2-((r+d)^2+h^2-2*r*(r+d)+2*r^2/3))=r^2 := by
  constructor <;> ring

/-- Subtracting contractions inside the fourth-power source removes
the two-contraction cross terms without a selected output. -/
theorem wick (two four v : ℝ) :
    (four+6*v*two)-6*v*two=four := by ring

/-- The even response has equal contributions with inverse-range weights. -/
theorem unsigned (r s : ℝ) (hr : 0 < r) (hs : 0 < s) :
    (r/r+s/s)/(1/r+1/s) = 2*r*s/(r+s) := by
  have h : 0 < r+s := add_pos hr hs
  field_simp
  ring

assert_no_sorry tent
assert_no_sorry symm
assert_no_sorry gain
assert_no_sorry centre
assert_no_sorry reciprocal
assert_no_sorry ambiguity
assert_no_sorry geometry
assert_no_sorry oneWay
assert_no_sorry wick
assert_no_sorry unsigned

end ReciprocalSeamV4.SeamFlight
