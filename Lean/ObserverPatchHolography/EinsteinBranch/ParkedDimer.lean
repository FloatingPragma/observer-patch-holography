import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic

/-! On a held material aperture the two orderings of a neutral vacancy and
an upper single have the same diagonal energy. The parity reader resolves
their two stationary levels, including when the reader retains its result. -/
namespace OPH.EinsteinBranch.ParkedDimer

/-- The registered exchange projector with gain j, plus the common diagonal
load and electric energy d, on a pair of swapped basis records. -/
noncomputable def energy (d j : ℝ) (u : ℝ × ℝ) : ℝ × ℝ :=
  (d*u.1 + j*(u.1-u.2)/2, d*u.2 + j*(u.2-u.1)/2)

theorem even_level (d j a : ℝ) : energy d j (a,a) = (d*a,d*a) := by
  simp [energy]

theorem odd_level (d j a : ℝ) :
    energy d j (a,-a) = ((d+j)*a,(d+j)*(-a)) := by
  apply Prod.ext <;> dsimp [energy] <;> ring

/-- The retained binary outcome is the energy lost when moving from the
measured blank to the matched even source. A store credited with that outcome
conserves the enclosed energy in each branch. -/
theorem tagged_store (base gain bank : ℝ) (odd : Bool) :
    (base + (if odd then gain else 0)) + bank =
    base + (bank + (if odd then gain else 0)) := by ring

/-- For commuting material and store energies the difference of the total
variances includes twice the covariance difference. A tagged correlated
battery may satisfy this identity even when a rigid translation cannot. -/
theorem store_variance (m b c m' b' c' : ℝ)
    (closed : m + b + 2*c = m' + b' + 2*c') :
    m' - m = -(b' - b) - 2*(c' - c) := by linarith

/-- On the original sharp preparations the three reservoir exchanges each
have gain -1/2, while the three guard exchanges have gain 1/2, 1/4, 1/4
in units of the material energy difference. Each site has an orthogonal
vacancy destination per live gate, giving one fourth of its squared
coefficient in the summed escape probability at short exposure. -/
theorem sharp_escape_floor (a b c x y z : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : 0 ≤ z)
    (gain : -(a+b+c)/2 + x/2 + y/4 + z/4 = -(1/2 : ℝ)) :
    1/12 ≤ (a^2+b^2+c^2+x^2+y^2+z^2)/4 := by
  have h : 1 ≤ a+b+c := by linarith
  have hsq : 1 ≤ (a+b+c)^2 := by nlinarith [sq_nonneg (a+b+c-1)]
  nlinarith [sq_nonneg (a-b), sq_nonneg (b-c), sq_nonneg (c-a),
    sq_nonneg x, sq_nonneg y, sq_nonneg z]

end OPH.EinsteinBranch.ParkedDimer
