import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Order.Group.Unbundled.Int
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# From two travellers' exchanges to the remaining edge energy

All costs are in whole units. Start on blank edges with one opposite
pair. For each exchange q = e f uses the incoming signed edge and
the lower home's load gain. Count the terminal exchange once, with A.
Only productive face repairs release energy. These rules are hypotheses
on a finite history. No arrival or settlement probability is assumed.
-/

namespace OPH.Duet.Balance

/-- From starting edge energy to the cut just after the strict exchange.
The remaining arguments count prior releases, odd moves (both hands),
the q sum for A including the terminal, and the odd q sum for B. -/
inductive Flight : ℤ → ℤ → ℤ → ℕ → ℤ → ℤ → Prop where
  | strict (E q : ℤ) : Flight E (E + 1 + 2*q) 0 0 q 0
  | moveA {E C L a b : ℤ} {m : ℕ} (q : ℤ)
      (tail : Flight (E+1+2*q) C L m a b) : Flight E C L (m+1) (q+a) b
  | moveB {E C L a b : ℤ} {m : ℕ} (q : ℤ)
      (tail : Flight (E+1+2*q) C L m a b) : Flight E C L (m+1) a (q+b)
  | face {E C L a b : ℤ} {m : ℕ} (w : ℤ) (hw : 0 ≤ w)
      (tail : Flight (E-w) C L m a b) : Flight E C (w+L) m a b

/-- Post-cancellation changes. Zero debits include all inert events,
both here and in Flight. -/
inductive After : ℤ → ℤ → ℤ → Prop where
  | stop (E : ℤ) : After E E 0
  | face {E F L : ℤ} (w : ℤ) (hw : 0 ≤ w)
      (tail : After (E-w) F L) : After E F (w+L)

variable {E C F past later a b t I : ℤ} {m : ℕ}

theorem at_cut (path : Flight E C past m a b) :
    C + past = E + m + 1 + 2*a + 2*b ∧ 0 ≤ past := by
  induction path with
  | strict => omega
  | moveA _ _ ih | moveB _ _ ih =>
    push_cast
    omega
  | face _ _ _ ih => omega

theorem after_cut (path : After C F later) :
    C = F + later ∧ 0 ≤ later := by
  induction path <;> omega

/-- The travelling phase index I and the partner's odd sum b give the
same total at cancellation and at any later cut. -/
theorem phase_energy (path : Flight 0 C past m a b) (post : After C F later)
    (sign : t*t = 1) (index : I = t*a) :
    F + (past + later) = C + past ∧
    C + past = (m : ℤ) + 1 + 2*t*I + 2*b := by
  have ha : 2*t*I = 2*a := by
    rw [index, ← mul_assoc, mul_assoc 2 t t, sign, mul_one]
  rw [ha]
  have h := at_cut path
  have g := after_cut post
  omega

/-- Use A's endpoint record in halves and B's total odd bills W. The
final edge energy must independently equal five. The additive constant
is unique for these readings with that final energy held fixed. -/
theorem endpoint_prediction (path : Flight 0 C past m a b) (post : After C F later)
    (sign : t*t = 1) (index : I = t*a) {mA mB : ℕ} {rin rout B W : ℤ}
    (moves : m = mA + mB) (partner : W = (mB : ℤ) + 2*b)
    (endpoint : 2*I = t * (rin - rout + B + 1 - (mA : ℤ))) (final : F = 5) :
    later = rin - rout + B + W + 2 - past - 5 ∧
    ∀ D : ℤ, later = rin - rout + B + W + D - past - 5 → D = 2 := by
  have h := phase_energy path post sign index
  have cancel : 2*t*I = rin - rout + B + 1 - (mA : ℤ) := by
    rw [mul_comm 2 t, mul_assoc t 2 I, endpoint, ← mul_assoc, sign, one_mul]
  constructor
  · omega
  · intro D hD
    omega

theorem parity (path : Flight 0 C past m a b) (post : After C F later) :
    (F + (past + later) - (m : ℤ) - 1) % 2 = 0 := by
  have h := at_cut path
  have g := after_cut post
  omega

/-- A signed unit-Lipschitz test on the edges bounds the integer energy.
For homes 0 and 13 take d to be the oriented distance differences with
sign chosen for positive pairing. Divergence and distance five must be
checked on the chosen graph and opening. -/
theorem distance_floor {ι : Type*} (S : Finset ι) (d e : ι → ℤ)
    (step : ∀ i ∈ S, -1 ≤ d i ∧ d i ≤ 1)
    (pairing : ∑ i ∈ S, d i * e i = 5) :
    5 ≤ ∑ i ∈ S, (e i)^2 := by
  rw [← pairing]
  refine Finset.sum_le_sum ?_
  intro i hi
  have h := step i hi
  have cases_d : d i = -1 ∨ d i = 0 ∨ d i = 1 := by omega
  rcases cases_d with h | h | h
  · rw [h, neg_one_mul, ← neg_sq]
    exact Int.le_self_sq _
  · rw [h, zero_mul]
    have hp := Int.natAbs_le_self_sq (e i)
    omega
  · rw [h, one_mul]
    exact Int.le_self_sq _

/-- At the cut, twenty reserves each at least three carry the whole
budget apart from edge energy. From 17 halves per home and two initial
signs the total is 172. Prior releases can be spent again. The 107
bound concerns only releases *after* the cut. -/
theorem bounds (path : Flight 0 C past m a b) (post : After C F later)
    {Q : ℤ} (budget : Q + C = 172) (reserves : 60 ≤ Q) (floor : 5 ≤ F) :
    0 ≤ past ∧ 5 + (past + later) ≤ C + past ∧
    C + past ≤ 112 + past ∧ 0 ≤ later ∧ later ≤ 107 ∧ 5 ≤ F ∧ F ≤ 112 := by
  have h := at_cut path
  have g := after_cut post
  omega

assert_no_sorry at_cut
assert_no_sorry after_cut
assert_no_sorry phase_energy
assert_no_sorry endpoint_prediction
assert_no_sorry parity
assert_no_sorry distance_floor
assert_no_sorry bounds

end OPH.Duet.Balance
