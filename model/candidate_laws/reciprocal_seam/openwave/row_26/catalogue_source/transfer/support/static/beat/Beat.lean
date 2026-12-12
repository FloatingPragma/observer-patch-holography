import Mathlib.Algebra.Group.Action.Defs
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.CutBeat
set_option autoImplicit false

/-- Pulling a dressed cut through the free step. Assume the same
scalar commutator on the tested Gauss sector throughout the flight. -/
theorem coherent {K V : Type*} [Monoid K] [MulAction K V]
    (T U : V → V) (z : K) (x : V)
    (linear : ∀ (a : K) (v : V), U (a • v) = a • U v)
    (shift : ∀ i : ℕ, U (T (U^[i] x)) = z • T (U (U^[i] x))) (n : ℕ) :
    U^[n] (T x) = z^n • T (U^[n] x) := by
  induction n with
  | zero => simp
  | succ i ih =>
    rw [Function.iterate_succ_apply', ih, linear, shift, pow_succ, mul_smul,
        Function.iterate_succ_apply']

/-- Fixed linear cut phases cancel in the two differences. -/
theorem control (m gain offset a b c : ℝ)
    (original : a = -gain*m+offset)
    (one : b = -gain*(m-6)+offset)
    (two : c = -gain*(m-12)+offset) :
    b-a=6*gain ∧ c-a=2*(b-a) := by
  constructor <;> linarith

/-- A detector outside the cut has the same transcript when each
adaptive operation under test intertwines the static translation and
each logged output is unchanged by it. -/
theorem sameRecords {X W : Type*} (T : X → X) (next : X → X) (read : X → W)
    (comm : ∀ x, next (T x) = T (next x)) (silent : ∀ x, read (T x) = read x)
    (x : X) (n : ℕ) : read (next^[n] (T x)) = read (next^[n] x) := by
  have h : next^[n] (T x) = T (next^[n] x) := by
    induction n with
    | zero => rfl
    | succ i ih => rw [Function.iterate_succ_apply', ih, comm, Function.iterate_succ_apply']
  rw [h,silent]

assert_no_sorry coherent
assert_no_sorry control
assert_no_sorry sameRecords
end ReciprocalSeam.CutBeat
