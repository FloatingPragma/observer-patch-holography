import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

/-!
# Coherent exchange on a translated flux preparation

A branch can update the material word and record a signed flux increment.
Its amplitude, increment and next word depend on the material word. A
gate can have several such branches. Alternatives with the same final
word and flux are summed coherently before the unread flux is traced.
-/
namespace OPH.EinsteinBranch.CoherentFluxTranslation

variable {S F : Type*} [DecidableEq S] [DecidableEq F] [AddCommGroup F]

/-- The stock can contain several owners, reference stocks and classical
record registers. The flux can contain all the oriented seams. -/
structure Branch (S F : Type*) where
  stock : S
  increment : F
  weight : ℂ

abbrev Gate (S F : Type*) := S → List (Branch S F)

noncomputable def amplitude (out : S) (target : F) (s : S) (f : F) :
    List (Gate S F) → ℂ
  | [] => if s = out ∧ f = target then 1 else 0
  | gate :: rest =>
    ((gate s).map fun t =>
      t.weight * amplitude out target t.stock (f + t.increment) rest).sum

/-- A sharp translation at preparation translates each final flux label,
including on histories that split, accumulate phase and reunite. -/
theorem amplitude_translate (out : S) (target : F) (s : S) (f g : F)
    (gates : List (Gate S F)) :
    amplitude out (target + g) s (f + g) gates = amplitude out target s f gates := by
  induction gates generalizing s f with
  | nil => simp [amplitude]
  | cons k ks ih =>
    have relocate (t : Branch S F) :
        amplitude out (target + g) t.stock (f + g + t.increment) ks =
          amplitude out target t.stock (f + t.increment) ks := by
      rw [add_right_comm f g t.increment]
      apply ih
    simp only [amplitude, relocate]

/-- The probability weight of one complete material word with the final
flux unread. Each finite gate list has only finitely many path endings. -/
noncomputable def materialWeight (out s : S) (f : F) (gates : List (Gate S F)) : ℝ :=
  ∑' t : F, Complex.normSq (amplitude out t s f gates)

/-- The complete material readout is invariant under a common displacement
of the initial sharp flux. Normalized quantum instruments give probabilities. -/
theorem materialWeight_translate (out s : S) (f g : F) (gates : List (Gate S F)) :
    materialWeight out s (f + g) gates = materialWeight out s f gates := by
  let e : F ≃ F := {
    toFun := fun x => x + g
    invFun := fun x => x - g
    left_inv := fun _ => by simp
    right_inv := fun _ => by simp }
  unfold materialWeight
  calc
    _ = ∑' t : F, Complex.normSq (amplitude out (t + g) s (f + g) gates) :=
      (e.tsum_eq (fun t => Complex.normSq (amplitude out t s (f + g) gates))).symm
    _ = _ := tsum_congr fun t => congrArg Complex.normSq (amplitude_translate out t s f g gates)

assert_no_sorry amplitude_translate
assert_no_sorry materialWeight_translate

end OPH.EinsteinBranch.CoherentFluxTranslation
