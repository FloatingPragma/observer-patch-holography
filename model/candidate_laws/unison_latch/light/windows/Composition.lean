import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Finite tests. The timing-to-reach interpretation is a hypothesis. -/
namespace UnisonLatch.Composition

-- The launch phases of two pulses need not be equal, known or assigned
-- to either clock. All supplied times here are in optical coordinates.
theorem two_windows {x y z p q r u b c : ℝ}
    (near₁ : p + u ≤ x) (quiet₁ : y < p + c)
    (near₂ : q + u ≤ y) (quiet₂ : z < q + c)
    (release : x ≤ r) (third : r + b ≤ z) :
    2*u+b < 2*c := by linarith

-- Suppose the angles of the endpoints are not known at all.
-- The four possible connections still each imply a forbidden route.
theorem no_composition {E : Type} (R : E → E → Prop)
    (trans : ∀ {i j k}, R i j → R j k → R i k)
    (p4 p54 a18 a38 b28 b40 : E)
    (left : R p4 a18 ∧ R p4 a38)
    (right : R p54 a18 ∧ R p54 a38)
    (quiet28 : ¬ R p4 b28)
    (quiet40 : ¬ R p54 b40) :
    ¬ (R a18 b28 ∨ R a18 b40 ∨ R a38 b28 ∨ R a38 b40) := by
  intro reaches
  rcases reaches with h | h | h | h
  · exact quiet28 (trans left.1 h)
  · exact quiet40 (trans right.1 h)
  · exact quiet28 (trans left.2 h)
  · exact quiet40 (trans right.2 h)

-- A slower channel has a necessary optical speed bound.
-- v is a fraction of the causal speed averaged with optical weight.
theorem speed {a b c q v : ℝ}
    (span : 0 < a) (transfer : a ≤ q) (pos : 0 ≤ v)
    (before : v*q < c-b) (geometry : c-b ≤ 0.672*a) :
    v < 0.672 := by
  apply (mul_lt_mul_iff_left₀ span).mp
  linarith [mul_le_mul_of_nonneg_left transfer pos]

-- If an independent static clock at angular offset h gives log ratio r
-- to accuracy e, and f'' = k with Taylor error m, bound X = a² G(n,n).
-- d is h². Geometry and the Taylor error are explicit hypotheses.
theorem displaced_clock {d k X z r e m : ℝ}
    (geometry : X = 3 - 2*k)
    (low : -m ≤ z - d*k/2) (high : z - d*k/2 ≤ m)
    (lo : -e ≤ r-z) (hi : r-z ≤ e) :
    -4*(e+m) ≤ d*(X-3)+4*r ∧ d*(X-3)+4*r ≤ 4*(e+m) := by
  rw [geometry]
  constructor <;> linarith

-- Equal readings at the screen allow both signs of X if the
-- unobserved normal second derivative remains free.
theorem prescribed_component (X : ℝ) :
    ∃ k : ℝ, X = 3 - 2*k := by
  refine ⟨(3-X)/2, ?_⟩
  linarith

-- A signed clock prediction at finite resolution. Here K = C_ell/a²,
-- d = h², x = change in a² G(n,n), u = area variation at equal
-- volume and r = measured change in log clock ratio. The residuals
-- may include the errors of both arms.
theorem entropy_clock {s η K d x u r E q p : ℝ}
    (hd : 0 < d) (hη : 0 < η) (hK : 0 < K)
    (stationary : s + η*u ≤ E)
    (area : -(u + K*x) ≤ q)
    (clock : d*x + 4*r ≤ p)
    (resolved : d*(E + η*q) + η*K*p < d*s) :
    r < 0 := by
  have a := mul_le_mul_of_nonneg_left stationary hd.le
  have b := mul_le_mul_of_nonneg_left area (mul_pos hd hη).le
  have c := mul_le_mul_of_nonneg_left clock (mul_pos hη hK).le
  by_contra! hr
  have z := mul_nonneg (mul_pos hη hK).le hr
  linarith only [a, b, c, z, resolved]

assert_no_sorry entropy_clock
assert_no_sorry displaced_clock
assert_no_sorry prescribed_component
assert_no_sorry two_windows
assert_no_sorry no_composition
assert_no_sorry speed

end UnisonLatch.Composition
