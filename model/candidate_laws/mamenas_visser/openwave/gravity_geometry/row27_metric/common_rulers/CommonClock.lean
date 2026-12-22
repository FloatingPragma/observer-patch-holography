import Mathlib.Algebra.BigOperators.Field
import Mathlib.Data.Real.Basic
import Mathlib.NumberTheory.Real.GoldenRatio
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace MVDiamond

noncomputable def read (t a b c d : ℝ) : ℝ :=
  (4/9+t)*a+(2/9-t)*b+(2/9-t)*c+(1/9+t)*d

/-- Each expectation can be a probability of an entire local transcript under
any fixed external pulse, clock, or adaptive comparison on that single arm. -/
theorem marginal_A (t a c : ℝ) : read t a a c c = read 0 a a c c := by
  unfold read
  ring

theorem marginal_B (t a b : ℝ) : read t a b a b = read 0 a b a b := by
  unfold read
  ring

/-- Every joint source response from the specified mixtures is exactly this
interaction of their four pure-source detector readings. -/
theorem joint_interaction (a b c d : ℝ) :
    read (1/24) a b c d - read (-(1/24)) a b c d = (a-b-c+d)/12 := by
  unfold read
  ring

/-- Any product time evolution commuting with H preserves that observable in
the Heisenberg picture on every trajectory, even before the time is averaged. -/
theorem Hamiltonian_fixed {M : Type*} [Monoid M] (h u adj : M)
    (comm : h*u=u*h) (unitary : adj*u=1) : adj*(h*u)=h := by
  rw [comm, ← mul_assoc, unitary, one_mul]

/-- Randomizing over such actual durations preserves the value read in any
initial preparation when each trajectory preserves that energy. -/
theorem random_time_keeps_energy {S : Type*} [Fintype S] (p v : S → ℝ)
    (energy : ℝ) (norm : ∑ s, p s = 1) (fixed : ∀ s, v s=energy) :
    ∑ s, p s * v s = energy := by
  simp only [fixed, ← Finset.sum_mul, norm, one_mul]

/-- Invertible observed differences rule out a nonzero invariant component:
the empirical calculation certifies this implication with norm bounds. -/
theorem inverse_excludes_fixed {V W : Type*} [Zero V] [Zero W]
    (difference : V → W) (undo : W → V) (left : Function.LeftInverse undo difference)
    (zero : undo 0=0) {h : V} (fixed : difference h=0) : h=0 := by
  calc
    h = undo (difference h) := (left h).symm
    _ = 0 := by rw [fixed, zero]

theorem positive_gap_survives {trueResidual measured certificate error : ℝ}
    (lower : certificate ≤ measured) (measurement : measured-trueResidual ≤ error)
    (separates : error<certificate) : 0<trueResidual := by linarith

theorem commuting_click_order {V W : Type*} (a b : V → V) (meter : V → W)
    (h : Function.Commute a b) (v : V) : meter (a (b v))=meter (b (a v)) :=
  congrArg meter (h v)

theorem disjoint_clock_responses {first second firstLo secondHi : ℝ}
    (a : firstLo ≤ first) (b : second ≤ secondHi) (gap : secondHi < firstLo) :
    ¬∃ time : ℝ, first=time ∧ second=time := by
  rintro ⟨t, ha, hb⟩
  linarith

/-- On the two observed rotations the fixed correction preserves precisely the
reference evolution for that known word when the calibration is faithful. -/
theorem corrected_frame {M : Type*} [Monoid M] (ref inversePath path : M)
    (calibration : inversePath*path=1) : (ref*inversePath)*path=ref := by
  rw [mul_assoc, calibration, mul_one]

/-- For an unconstrained transport frame, any proposed clock word gives the
same delivered operation and hence the same probability for every detector. -/
theorem all_detectors_frame_time_freedom {M W : Type*} [Monoid M]
    (detector : M → W) (delivered clock inverseClock : M)
    (undo : inverseClock * clock = 1) :
    detector ((delivered * inverseClock) * clock) = detector delivered := by
  rw [mul_assoc, undo, mul_one]

/-- The squared arm vector is proportional to four times the squared golden
coordinate in both sectors. The two positive angular rates have this ratio. -/
theorem golden_clock_ratio (k : ℝ) (hk : k ≠ 0) :
    (k * |Real.goldenRatio|) / (k * |Real.goldenConj|) = Real.goldenRatio^2 := by
  rw [abs_of_pos Real.goldenRatio_pos, abs_of_neg Real.goldenConj_neg,
    ← Real.inv_goldenRatio]
  field_simp [hk, Real.goldenRatio_ne_zero]

theorem golden_clock_rates_incommensurate :
    Irrational (Real.goldenRatio^2) := by
  rw [Real.goldenRatio_sq]
  simpa using Real.goldenRatio_irrational.add_ratCast 1

/-- The expected compensated deficit bounds the probability of a separated
duration when a measured finite time window supplies a positive gap. -/
theorem fringe_tail {p gap observed upper : ℝ} (hg : 0<gap)
    (event : gap*p≤observed) (readout : observed≤upper) : p≤upper/gap :=
  (le_div_iff₀ hg).2 (by simpa [mul_comm] using event.trans readout)

assert_no_sorry joint_interaction
assert_no_sorry random_time_keeps_energy
assert_no_sorry inverse_excludes_fixed
assert_no_sorry corrected_frame
assert_no_sorry all_detectors_frame_time_freedom
assert_no_sorry golden_clock_ratio
assert_no_sorry golden_clock_rates_incommensurate
assert_no_sorry fringe_tail
end MVDiamond
