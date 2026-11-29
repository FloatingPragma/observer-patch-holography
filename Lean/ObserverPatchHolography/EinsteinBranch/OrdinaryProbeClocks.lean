import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace OPH.EinsteinBranch.OrdinaryProbeClocks

/-- The two marginal publication probabilities and the joint facing probability
determine the law of every terminal score on the four sharp words. -/
def read (l r j a b c d : ℝ) : ℝ :=
  (1-l-r+j)*a + (r-j)*b + (l-j)*c + j*d

theorem fixed_marginals (l r j δ a b c d : ℝ) :
    read l r (j+δ) a b c d - read l r j a b c d = δ*(a-b-c+d) := by
  unfold read
  ring

/-- A sharp contact with an adjacent double loses its exchange increment and
changes its contrast cost, after subtracting the six-private-contact store. -/
theorem insertion_frequency (degree touching κ : ℝ) :
    (degree-touching)/2 - 4*κ*touching =
    degree/2-(4*κ+1/2)*touching := by ring

/-- The first local frequency only reads the probability of its own facing bit. -/
theorem one_clock (l r j x q : ℝ) :
    read l r j x x (x-q) (x-q) = x-q*l := by
  unfold read
  ring

/-- Independent readouts on two copies of the same classical publication
measure the covariance of the conditional insertion frequencies. -/
theorem two_clock_covariance (l r j x y q : ℝ) :
    read l r j (x*y) (x*(y-q)) ((x-q)*y) ((x-q)*(y-q)) -
    (x-q*l)*(y-q*r) = q^2*(j-l*r) := by
  unfold read
  ring

/-- At fixed singles the entire change of the measured diagonal energy is
fixed by the covariance, for any separated single contributions. -/
theorem binding_from_clocks (l r j δ a b c d κ : ℝ) :
    let q := 4*κ + 1/2
    let energy := fun z => read l r z (a+c) (a+d) (b+c) (b+d-2*q)
    let cov := fun z => q^2*(z-l*r)
    q*(energy (j+δ)-energy j) = -2*(cov (j+δ)-cov j) := by
  dsimp [read]
  ring

/-- Any positive addition on rails covered by at least one spectator changes
the summed insertion frequency in a definite direction. -/
theorem ordinary_touch_census {n : ℕ} (w touched : Fin n → ℝ) (q : ℝ)
    (hw : ∀ i, 0 ≤ w i) (ht : ∀ i, 1 ≤ touched i)
    (dose : 0 < ∑ i, w i) (gain : 0 < q) :
    -q * (∑ i, w i * touched i) < 0 := by
  have term (i : Fin n) : w i ≤ w i * touched i := by
    simpa using mul_le_mul_of_nonneg_left (ht i) (hw i)
  have cmp : (∑ i, w i) ≤ ∑ i, w i * touched i := Finset.sum_le_sum fun i _ => term i
  exact mul_neg_of_neg_of_pos (neg_neg_of_pos gain) (dose.trans_le cmp)

assert_no_sorry fixed_marginals
assert_no_sorry insertion_frequency
assert_no_sorry one_clock
assert_no_sorry two_clock_covariance
assert_no_sorry binding_from_clocks
assert_no_sorry ordinary_touch_census
#print axioms fixed_marginals
#print axioms insertion_frequency
#print axioms one_clock
#print axioms two_clock_covariance
#print axioms binding_from_clocks
#print axioms ordinary_touch_census

end OPH.EinsteinBranch.OrdinaryProbeClocks
