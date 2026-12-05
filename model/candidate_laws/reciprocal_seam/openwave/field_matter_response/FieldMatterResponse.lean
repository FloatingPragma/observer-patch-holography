import Mathlib.Data.Complex.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.Group.Hom.Basic
import Mathlib.Util.AssertNoSorry

/-! Common affine field schedules preserve interference between histories
after one common background translation. The finite indices below enumerate
histories. They do not impose a finite or periodic field alphabet. -/

namespace ReciprocalSeam.FieldMatterResponse

variable {F : Type*} [AddCommGroup F]

/-- Every history uses the same linear maps, with its own matter impulses. -/
def run {Step : Type*} (linear : Step → F →+ F) (impulse : Step → F)
    (steps : List Step) (x : F) : F :=
  steps.foldl (fun w step => linear step w + impulse step) x

theorem run_translate {Step : Type*} (linear : Step → F →+ F) (impulse : Step → F)
    (steps : List Step) (x d : F) :
    run linear impulse steps (x + d) =
      run linear impulse steps x + run linear (fun _ => 0) steps d := by
  induction steps generalizing x d with
  | nil => rfl
  | cons step steps ih =>
    change run linear impulse steps (linear step (x + d) + impulse step) = _
    rw [map_add, add_right_comm, ih]
    change _ = _ + run linear (fun _ => 0) steps (linear step d + 0)
    rw [add_zero]
    rfl

/-- Each contribution retains its environmental labels until the trace.
The record index can include every stock, a reference, a coin and a collar. -/
noncomputable def reduced {Path Record Env : Type*} [Fintype Path]
    [DecidableEq Record] [DecidableEq Env]
    (record : Path → Record) (env : Path → Env) (amp : Path → ℂ) (a b : Record) : ℂ :=
  ∑ p, ∑ q, if record p = a ∧ record q = b ∧ env p = env q
    then amp p * star (amp q) else 0

/-- Common affine schedules preserve every reduced matrix element, including
cross terms between different histories. A path copy belongs in the environment. -/
theorem reduced_under_common_schedule {Step Path Record Copy : Type*} [Fintype Path]
    [DecidableEq Record] [DecidableEq Copy] [DecidableEq F]
    (linear : Step → F →+ F) (impulse : Path → Step → F) (steps : List Step)
    (initial : Path → F) (copy : Path → Copy) (record : Path → Record)
    (amp : Path → ℂ) (d : F) (a b : Record) :
    reduced record (fun p => (run linear (impulse p) steps (initial p + d), copy p)) amp a b =
    reduced record (fun p => (run linear (impulse p) steps (initial p), copy p)) amp a b := by
  unfold reduced
  apply Finset.sum_congr rfl
  intro p _
  apply Finset.sum_congr rfl
  intro q _
  simp only [run_translate, Prod.mk.injEq, add_left_inj]

assert_no_sorry run_translate
assert_no_sorry reduced_under_common_schedule

end ReciprocalSeam.FieldMatterResponse
