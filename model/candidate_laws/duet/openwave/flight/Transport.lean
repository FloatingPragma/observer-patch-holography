import Mathlib.Data.Complex.BigOperators
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# A reserve reading and a four-phase terminal measurement

Follow one identified hand, including its exchange to the receiving home
at the final strict repair. Reserves and other payments are in half units.
The route rules below are hypotheses on those records. They do not
assert that a meeting occurs, or that the terminal detector has the
specified conditional response. Pooling requires the same route weights
at each preparation, determined before reading the terminal tags.
-/

namespace OPH.Duet.Transport

/-- A finite route from reserve `rin` to `rout` with other changes `B`,
`m` odd moves, and sum `q` of incoming edge times lower-home gain over
odd moves and the strict terminal exchange. Constructors prepend an
event. Holds and waits with no reserve change are allowed with b = 0. -/
inductive Route : ℤ → ℤ → ℤ → ℕ → ℤ → Prop where
  | terminal (r e f : ℤ) : Route r (r + (1 - 2*(e*f))) 0 0 (e*f)
  | move {r out B q : ℤ} {m : ℕ} (e f : ℤ)
      (tail : Route (r - (1 + 2*(e*f))) out B m q) :
      Route r out B (m+1) (e*f + q)
  | other {r out B q : ℤ} {m : ℕ} (b : ℤ)
      (tail : Route (r+b) out B m q) : Route r out (b+B) m q

variable {rin rout B q : ℤ} {m : ℕ}

/-- The endpoint combination is necessarily even. -/
theorem balance (route : Route rin rout B m q) :
    rin - rout + B + 1 - (m : ℤ) = 2*q := by
  induction route with
  | terminal => ring
  | move e f _ ih =>
    push_cast
    omega
  | other _ _ ih => omega

/-- For a fixed sign t = ±1 the index is t q. Once the payment
rules hold, this identity needs no restriction on t or on the gains. -/
theorem phase_index (route : Route rin rout B m q) (t : ℤ) :
    2 * (t*q) = t * (rin - rout + B + 1 - (m : ℤ)) := by
  rw [balance route]
  ring

/-- Equal reserve data, other changes and move counts suffice, even if
the incoming signed edges or actual paths differ. -/
theorem unique_index {q' : ℤ} (route : Route rin rout B m q)
    (alt : Route rin rout B m q') : q = q' := by
  have h := (balance route).symm.trans (balance alt)
  omega

noncomputable section

open scoped ComplexConjugate
open Complex (I)

/-- Arithmetic mean of 2 conj(u) conj(c) Y over the four phases,
with Y replaced by its conditional mean at that phase. -/
def readFour (c : ℂ) (Y : ℂ → ℝ) : ℂ :=
  let term := fun u : ℂ => 2 * conj u * conj c * (Y u : ℂ)
  (term 1 + term I + term (-1) + term (-I)) / 4

/-- A common real offset in the response cancels. Only the four
displayed means are required. No assumption about a single draw. -/
theorem four_phase (c z : ℂ) (d : ℝ) (Y : ℂ → ℝ)
    (h : ∀ u ∈ ({1, I, -1, -I} : Finset ℂ), Y u = d + (u*c*z).re) :
    readFour c Y = (Complex.normSq c : ℂ) * z := by
  unfold readFour
  dsimp only
  rw [h 1 (by simp), h I (by simp), h (-1) (by simp), h (-I) (by simp)]
  rw [div_eq_iff (by norm_num : (4 : ℂ) ≠ 0), Complex.normSq_eq_conj_mul_self]
  apply Complex.ext <;> simp <;> ring

variable {ι : Type*} (S : Finset ι) (w : ι → ℝ) (c : ι → ℂ)

/-- A common z survives unknown route frequencies. The coefficients
may have different complex phases. The weight of a route is the same
at every preparation. A missed route can carry zero coefficient. -/
theorem pooled (z : ℂ) (d : ι → ℝ) (Y : ι → ℂ → ℝ)
    (h : ∀ j ∈ S, ∀ u ∈ ({1, I, -1, -I} : Finset ℂ),
      Y j u = d j + (u * c j * z).re) :
    (∑ j ∈ S, (w j : ℂ) * readFour (c j) (Y j)) =
      ((∑ j ∈ S, w j * Complex.normSq (c j) : ℝ) : ℂ) * z := by
  rw [Complex.ofReal_sum, Finset.sum_mul]
  refine Finset.sum_congr rfl ?_
  intro j hj
  rw [four_phase (c j) z (d j) (Y j) (h j hj), Complex.ofReal_mul, mul_assoc]

theorem signal_pos (hw : ∀ j ∈ S, 0 ≤ w j)
    (seen : ∃ j ∈ S, 0 < w j ∧ c j ≠ 0) :
    0 < ∑ j ∈ S, w j * Complex.normSq (c j) := by
  obtain ⟨j, hj, hp, hc⟩ := seen
  exact Finset.sum_pos' (fun i hi => mul_nonneg (hw i hi) (Complex.normSq_nonneg _))
    ⟨j, hj, mul_pos hp (Complex.normSq_pos.mpr hc)⟩

/-- Recover the common complex response when at least one route has
positive weight and nonzero coefficient. -/
theorem recover (z : ℂ) (d : ι → ℝ) (Y : ι → ℂ → ℝ)
    (h : ∀ j ∈ S, ∀ u ∈ ({1, I, -1, -I} : Finset ℂ),
      Y j u = d j + (u * c j * z).re)
    (hw : ∀ j ∈ S, 0 ≤ w j) (seen : ∃ j ∈ S, 0 < w j ∧ c j ≠ 0) :
    (∑ j ∈ S, (w j : ℂ) * readFour (c j) (Y j)) /
      ((∑ j ∈ S, w j * Complex.normSq (c j) : ℝ) : ℂ) = z := by
  have hn := Complex.ofReal_ne_zero.mpr (signal_pos S w c hw seen).ne'
  rw [pooled S w c z d Y h, mul_comm _ z, mul_div_cancel_right₀ _ hn]

assert_no_sorry balance
assert_no_sorry phase_index
assert_no_sorry unique_index
assert_no_sorry four_phase
assert_no_sorry pooled
assert_no_sorry signal_pos
assert_no_sorry recover

end
end OPH.Duet.Transport
