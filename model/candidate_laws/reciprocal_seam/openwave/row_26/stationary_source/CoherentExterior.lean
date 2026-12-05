import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace OPH.ReciprocalSeam.CoherentExterior

/-- A term of a dressed matter operation writes a charge increment. Translating
the incoming flux translates each term's output and does not change its amplitude. -/
def dressedColumn {M A E : Type*} [AddCommGroup E]
    (terms : List (M × A × E)) (flux : E) : List (M × A × E) :=
  terms.map fun (material, amplitude, increment) => (material, amplitude, flux + increment)

theorem dressedColumn_translate {M A E : Type*} [AddCommGroup E]
    (terms : List (M × A × E)) (e d : E) :
    dressedColumn terms (e + d) =
      (dressedColumn terms e).map (fun (m, a, h) => (m, a, h + d)) := by
  simp only [dressedColumn, List.map_map]
  apply List.map_congr_left
  rintro ⟨m, a, h⟩ _
  simp [add_right_comm]

/-- The explicit amplitude sum for the entry of the retained density matrix.
Two paths interfere just when their unread labels agree. The finset lists the
paths admitted by the particular finite instrument and one public history. -/
noncomputable def retainedEntry {I V H : Type*} [DecidableEq V] [DecidableEq H]
    (paths : Finset I) (visible : I → V) (hidden : I → H)
    (amplitude : I → ℂ) (left right : V) : ℂ :=
  ∑ i ∈ paths, ∑ j ∈ paths,
    if visible i = left ∧ visible j = right ∧ hidden i = hidden j
    then amplitude i * star (amplitude j) else 0

/-- Equality of off-diagonal entries as well as sharp probabilities. A source
translation on unread labels preserves every interference condition. -/
theorem retainedEntry_relabel {I V H : Type*} [DecidableEq V] [DecidableEq H]
    (paths : Finset I) (visible : I → V) (hidden : I → H)
    (amplitude : I → ℂ) (left right : V) (relabel : H → H)
    (oneToOne : Function.Injective relabel) :
    retainedEntry paths visible (relabel ∘ hidden) amplitude left right =
      retainedEntry paths visible hidden amplitude left right := by
  simp only [retainedEntry, Function.comp_apply, oneToOne.eq_iff]

/-- Any choice based on past public outcomes induces the same history law when
the conditional outcome weights for the two preparations are equal. This does
not require those outcomes to come from a sharp or diagonal matter detector. -/
def historyWeight {R Cmd : Type*} (policy : List R → Cmd)
    (weight : List R → Cmd → R → ℝ) : List R → List R → ℝ
  | _, [] => 1
  | hist, observed :: more =>
    weight hist (policy hist) observed * historyWeight policy weight (hist ++ [observed]) more

theorem historyWeight_eq {R Cmd : Type*} (policy : List R → Cmd)
    (first second : List R → Cmd → R → ℝ)
    (same : ∀ h r, first h (policy h) r = second h (policy h) r)
    (hist observed : List R) :
    historyWeight policy first hist observed = historyWeight policy second hist observed := by
  induction observed generalizing hist with
  | nil => rfl
  | cons r rs ih => simp only [historyWeight, same, ih]

assert_no_sorry dressedColumn_translate
assert_no_sorry retainedEntry_relabel
assert_no_sorry historyWeight_eq

end OPH.ReciprocalSeam.CoherentExterior
