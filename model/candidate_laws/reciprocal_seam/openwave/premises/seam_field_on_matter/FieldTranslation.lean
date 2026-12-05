-- Check from the RER root:
--   (cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/premises/seam_field_on_matter/FieldTranslation.lean)
import Mathlib.Algebra.Group.Hom.Defs
import Mathlib.Algebra.Group.Basic
import Mathlib.Data.List.Basic
import Mathlib.Data.Matrix.Mul

/-!
# Translating the incident field word changes no matter record

A set of alternatives is a list of terms. A term carries an amplitude, a matter word (stocks,
collars and every classical record) and one sharp field word (all seam values and all face
values). The registered Reciprocal Seam operations are of two kinds.

* `Op.write`: a material operation. The outgoing coefficients, matter words and written
  shifts of the field word depend on the matter word alone. Strict repair, quiet repair,
  abstention and the booked full exchange are of this kind (`electric.py`, `repair_terms`
  and `swap_term`; the symbolic-flux census of `material_terms.py` in this folder checks it
  for all 49 ordered stock pairs).
* `Op.evolve`: a field operation on every term, an additive map of the field word plus a
  constant word, with the amplitude unchanged. The source-free face step and its inverse are
  of this kind when they act on the sharp word of every term at unit weight (`electricStep`
  below; `cell_census.py` in this folder checks the registered step against it). The
  registered code applies the step to one sharp word. Its term-by-term use is the coherent
  extension that the research record declares. `AffinePhase.lean` in this folder treats a
  field operation that also multiplies the amplitude by a phase affine in the word.

`run_translate` is the finite implication: starting from an incident word translated by `τ`,
every sequence of operations returns the same terms with every field word translated by one
common word `carried ops τ`. So amplitudes and matter words agree term by term
(`records_eq`), two terms share a field word in one run exactly when they do in the other
(`pattern_eq`), and every reader that is unchanged by a common translation of all field
words returns the same reading (`reading_eq`). A sequence of `Op.write` operations alone
is the case of the registered material operations with no face step between them.
-/

namespace ReciprocalSeam.FieldTranslation

universe u v w

/-- One term of a set of alternatives. -/
structure Term (A : Type u) (M : Type v) (Φ : Type w) where
  amp : A
  matter : M
  word : Φ

variable {A : Type u} {M : Type v} {Φ : Type w} [Mul A] [AddCommGroup Φ]

/-- A registered operation on one term. -/
inductive Op (A : Type u) (M : Type v) (Φ : Type w) [AddCommGroup Φ] where
  /-- Material write: coefficient, new matter word and written shift, from matter alone. -/
  | write (terms : M → List (A × M × Φ))
  /-- Field operation on sharp words, `F ↦ L F + c`, amplitude unchanged. -/
  | evolve (L : Φ →+ Φ) (c : Φ)

namespace Op

/-- The terms that one operation makes from one term. -/
def apply : Op A M Φ → Term A M Φ → List (Term A M Φ)
  | write terms, t => (terms t.matter).map fun x => ⟨t.amp * x.1, x.2.1, t.word + x.2.2⟩
  | evolve L c, t => [⟨t.amp, t.matter, L t.word + c⟩]

/-- How one operation carries a translation of the incident word. -/
def carry : Op A M Φ → Φ → Φ
  | write _, τ => τ
  | evolve L _, τ => L τ

end Op

/-- Translate the field word of a term. -/
def translate (τ : Φ) (t : Term A M Φ) : Term A M Φ := ⟨t.amp, t.matter, t.word + τ⟩

/-- Apply a sequence of operations to a list of terms. -/
def run : List (Op A M Φ) → List (Term A M Φ) → List (Term A M Φ)
  | [], s => s
  | op :: ops, s => run ops (s.flatMap op.apply)

/-- The translation that a whole sequence carries to its end. -/
def carried : List (Op A M Φ) → Φ → Φ
  | [], τ => τ
  | op :: ops, τ => carried ops (op.carry τ)

theorem apply_translate (op : Op A M Φ) (τ : Φ) (t : Term A M Φ) :
    op.apply (translate τ t) = (op.apply t).map (translate (op.carry τ)) := by
  cases op with
  | write terms =>
    simp [Op.apply, Op.carry, translate, add_right_comm]
  | evolve L c =>
    simp [Op.apply, Op.carry, translate, map_add, add_right_comm]

theorem flatMap_translate (op : Op A M Φ) (τ : Φ) (s : List (Term A M Φ)) :
    (s.map (translate τ)).flatMap op.apply =
      (s.flatMap op.apply).map (translate (op.carry τ)) := by
  induction s with
  | nil => rfl
  | cons t s ih => simp [List.flatMap_cons, apply_translate, ih]

/-- **Translation covariance.** A translated incident word gives the same terms with every
field word translated by one common word. -/
theorem run_translate (ops : List (Op A M Φ)) (s : List (Term A M Φ)) (τ : Φ) :
    run ops (s.map (translate τ)) = (run ops s).map (translate (carried ops τ)) := by
  induction ops generalizing s τ with
  | nil => rfl
  | cons op ops ih => simp only [run, carried, flatMap_translate, ih]

/-- What a matter observer holds of one term. -/
def record (t : Term A M Φ) : A × M := (t.amp, t.matter)

/-- Amplitudes and matter words agree term by term. -/
theorem records_eq (ops : List (Op A M Φ)) (s : List (Term A M Φ)) (τ : Φ) :
    (run ops (s.map (translate τ))).map record = (run ops s).map record := by
  rw [run_translate, List.map_map]
  rfl

omit [Mul A] in
/-- The difference of the field words of two terms is unchanged by a common translation. -/
theorem word_sub_translate (τ : Φ) (t t' : Term A M Φ) :
    (translate τ t).word - (translate τ t').word = t.word - t'.word := by
  simp [translate]

/-- Matter records together with the table of which terms share a field word. Every reduced
matter record with all seams and faces unread is a function of this pair. -/
def pattern [DecidableEq Φ] (s : List (Term A M Φ)) : List (A × M) × List (List Bool) :=
  (s.map record, s.map fun t => s.map fun t' => decide (t.word = t'.word))

omit [Mul A] in
theorem pattern_translate [DecidableEq Φ] (τ : Φ) (s : List (Term A M Φ)) :
    pattern (s.map (translate τ)) = pattern s := by
  simp [pattern, record, translate, List.map_map, Function.comp_def]

/-- Two preparations that differ by a translation of the incident field word have the same
matter records and the same coincidences of field words after every sequence. -/
theorem pattern_eq [DecidableEq Φ] (ops : List (Op A M Φ)) (s : List (Term A M Φ)) (τ : Φ) :
    pattern (run ops (s.map (translate τ))) = pattern (run ops s) := by
  rw [run_translate, pattern_translate]

/-- Every reader that a common translation of all field words leaves unchanged returns the
same reading for the two preparations. The matter-only reader and the reader that exchanges
alternatives with a programmed translation are of this kind. -/
theorem reading_eq {R : Type*} (read : List (Term A M Φ) → R)
    (hread : ∀ (τ : Φ) (s : List (Term A M Φ)), read (s.map (translate τ)) = read s)
    (ops : List (Op A M Φ)) (s : List (Term A M Φ)) (τ : Φ) :
    read (run ops (s.map (translate τ))) = read (run ops s) := by
  rw [run_translate, hread]

/-! ## The source-free face step is a field operation -/

section FaceStep

variable {S F : Type*} [Fintype S] [Fintype F] {K : Type*} [CommRing K]

/-- The registered face step on sharp seam values `E` and face values `B`:
`B' = B - h Cᵀ E`, then `E' = E + h C B'` (`SPEC.md`, Electric seams). -/
def electricStep (C : Matrix S F K) (h : K) (x : (S → K) × (F → K)) : (S → K) × (F → K) :=
  let B' := x.2 - h • (C.transpose.mulVec x.1)
  (x.1 + h • (C.mulVec B'), B')

theorem electricStep_add (C : Matrix S F K) (h : K) (x y : (S → K) × (F → K)) :
    electricStep C h (x + y) = electricStep C h x + electricStep C h y := by
  ext i
  · simp only [electricStep, Prod.fst_add, Prod.snd_add, Matrix.mulVec_add, Matrix.mulVec_sub,
      Matrix.mulVec_smul, smul_add, smul_sub, Pi.add_apply, Pi.sub_apply]
    ring
  · simp only [electricStep, Prod.fst_add, Prod.snd_add, Matrix.mulVec_add, smul_add,
      Pi.add_apply, Pi.sub_apply]
    ring

/-- The face step as an additive map of the field word. -/
def electricStepHom (C : Matrix S F K) (h : K) : ((S → K) × (F → K)) →+ ((S → K) × (F → K)) :=
  AddMonoidHom.mk' (electricStep C h) (electricStep_add C h)

/-- The face step as a registered field operation. -/
def faceStep (A : Type u) (M : Type v) (C : Matrix S F K) (h : K) :
    Op A M ((S → K) × (F → K)) :=
  Op.evolve (electricStepHom C h) 0

end FaceStep

end ReciprocalSeam.FieldTranslation

#print axioms ReciprocalSeam.FieldTranslation.run_translate
#print axioms ReciprocalSeam.FieldTranslation.records_eq
#print axioms ReciprocalSeam.FieldTranslation.pattern_eq
#print axioms ReciprocalSeam.FieldTranslation.reading_eq
#print axioms ReciprocalSeam.FieldTranslation.electricStep_add
