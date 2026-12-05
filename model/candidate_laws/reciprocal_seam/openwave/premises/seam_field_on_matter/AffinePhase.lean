-- Check from the RER root:
--   (cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/premises/seam_field_on_matter/AffinePhase.lean)
import Mathlib.Algebra.Group.Hom.Defs
import Mathlib.Algebra.Group.Basic
import Mathlib.Data.List.Basic

/-!
# Translation covariance with an affine word phase

`FieldTranslation.lean` in this folder proves the case in which a field operation leaves the
amplitude unchanged. This file proves the case in which a field operation multiplies the amplitude
by a phase that is affine in the field word. A phase that is quadratic in the word is not of this
kind and is outside both files.

A field operation `Op.evolve L c p` sends a term with amplitude `a` and word `F` to the term with
amplitude `a * p.χ F` and word `L F + c`. The word phase `p.χ` is affine in the sense that a
translation of the word by `τ` multiplies it by a factor `p.κ τ` that does not depend on the word
(`χ F = exp (i (ℓ F + c₀))` has `κ τ = exp (i ℓ τ)`). The unit-weight step is `χ = κ = 1`.

`run_move`: starting from an incident list whose words are all translated by `τ`, every sequence
of operations returns the same terms, with every word translated by the one word `carried ops τ`
and every amplitude multiplied by the one factor `factors ops τ`.
-/

namespace ReciprocalSeam.AffinePhase

universe u v w

structure Term (A : Type u) (M : Type v) (Φ : Type w) where
  amp : A
  matter : M
  word : Φ

/-- A word phase whose change under a translation of the word is a factor that depends on the
translation alone. -/
structure Phase (A : Type u) (Φ : Type w) [CommMonoid A] [AddCommGroup Φ] where
  χ : Φ → A
  κ : Φ → A
  affine : ∀ F τ, χ (F + τ) = κ τ * χ F

variable {A : Type u} {M : Type v} {Φ : Type w} [CommMonoid A] [AddCommGroup Φ]

inductive Op (A : Type u) (M : Type v) (Φ : Type w) [CommMonoid A] [AddCommGroup Φ] where
  /-- Material write: coefficient, new matter word and written shift, from matter alone. -/
  | write (terms : M → List (A × M × Φ))
  /-- Field operation on sharp words, `F ↦ L F + c`, amplitude multiplied by `p.χ F`. -/
  | evolve (L : Φ →+ Φ) (c : Φ) (p : Phase A Φ)

namespace Op

def apply : Op A M Φ → Term A M Φ → List (Term A M Φ)
  | write terms, t => (terms t.matter).map fun x => ⟨t.amp * x.1, x.2.1, t.word + x.2.2⟩
  | evolve L c p, t => [⟨t.amp * p.χ t.word, t.matter, L t.word + c⟩]

def carry : Op A M Φ → Φ → Φ
  | write _, τ => τ
  | evolve L _ _, τ => L τ

/-- The factor that one operation gives every term when the incident word is translated. -/
def factor : Op A M Φ → Φ → A
  | write _, _ => 1
  | evolve _ _ p, τ => p.κ τ

end Op

/-- Multiply the amplitude by `k` and translate the word by `τ`. -/
def move (k : A) (τ : Φ) (t : Term A M Φ) : Term A M Φ := ⟨k * t.amp, t.matter, t.word + τ⟩

def run : List (Op A M Φ) → List (Term A M Φ) → List (Term A M Φ)
  | [], s => s
  | op :: ops, s => run ops (s.flatMap op.apply)

def carried : List (Op A M Φ) → Φ → Φ
  | [], τ => τ
  | op :: ops, τ => carried ops (op.carry τ)

def factors : List (Op A M Φ) → Φ → A
  | [], _ => 1
  | op :: ops, τ => op.factor τ * factors ops (op.carry τ)

theorem apply_move (op : Op A M Φ) (k : A) (τ : Φ) (t : Term A M Φ) :
    op.apply (move k τ t) = (op.apply t).map (move (k * op.factor τ) (op.carry τ)) := by
  cases op with
  | write terms =>
    simp [Op.apply, Op.carry, Op.factor, move, mul_assoc, add_right_comm]
  | evolve L c p =>
    simp only [Op.apply, Op.carry, Op.factor, move, List.map_cons, List.map_nil, map_add,
      p.affine]
    congr 2
    · rw [mul_assoc, mul_assoc, mul_left_comm t.amp]
    · rw [add_right_comm]

theorem flatMap_move (op : Op A M Φ) (k : A) (τ : Φ) (s : List (Term A M Φ)) :
    (s.map (move k τ)).flatMap op.apply =
      (s.flatMap op.apply).map (move (k * op.factor τ) (op.carry τ)) := by
  induction s with
  | nil => rfl
  | cons t s ih => simp [List.flatMap_cons, apply_move, ih]

/-- **Translation covariance with an affine word phase.** -/
theorem run_move (ops : List (Op A M Φ)) (s : List (Term A M Φ)) (k : A) (τ : Φ) :
    run ops (s.map (move k τ)) =
      (run ops s).map (move (k * factors ops τ) (carried ops τ)) := by
  induction ops generalizing s k τ with
  | nil => simp [run, factors, carried]
  | cons op ops ih => simp only [run, carried, factors, flatMap_move, ih, mul_assoc]

/-- A translated incident word gives the same terms, one common factor on every amplitude and
one common translation of every word. -/
theorem run_translate (ops : List (Op A M Φ)) (s : List (Term A M Φ)) (τ : Φ) :
    run ops (s.map (move 1 τ)) =
      (run ops s).map (move (factors ops τ) (carried ops τ)) := by
  simpa using run_move ops s 1 τ

/-- Matter words agree term by term, and the amplitudes agree up to the one common factor. -/
theorem matter_eq (ops : List (Op A M Φ)) (s : List (Term A M Φ)) (τ : Φ) :
    (run ops (s.map (move 1 τ))).map (fun t => (t.amp, t.matter)) =
      (run ops s).map (fun t => (factors ops τ * t.amp, t.matter)) := by
  rw [run_translate, List.map_map]
  rfl

/-- Every reader that is unchanged by the one common factor `factors ops τ` on all amplitudes
together with one common translation of all words returns the same reading for the two
preparations. Born probabilities of a recombining reader with seams and faces unread, or with a
programmed translation, are of this kind when the factor has modulus one, which holds when
every `p.κ` has modulus one. -/
theorem reading_eq {R : Type*} (read : List (Term A M Φ) → R)
    (ops : List (Op A M Φ)) (s : List (Term A M Φ)) (τ : Φ)
    (hread : ∀ (σ : Φ) (s' : List (Term A M Φ)),
      read (s'.map (move (factors ops τ) σ)) = read s') :
    read (run ops (s.map (move 1 τ))) = read (run ops s) := by
  rw [run_translate, hread]

end ReciprocalSeam.AffinePhase

#print axioms ReciprocalSeam.AffinePhase.run_move
#print axioms ReciprocalSeam.AffinePhase.run_translate
#print axioms ReciprocalSeam.AffinePhase.matter_eq
#print axioms ReciprocalSeam.AffinePhase.reading_eq
