import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

/-!
# Signed launches on an adaptive optical readout

Three matched preparations use a positive launch, a blank and the reversed
launch. The background may radiate and receive a different common drive
on each source setting. A controller chooses its next face menu, pulse,
detectors and stopping decision from the retained comparison transcript.
-/
namespace OPH.EinsteinBranch.AdaptiveOpticalReadout

variable {V E B I O : Type*} [AddCommGroup V] [AddCommGroup E] [AddCommGroup B]

/-- The face kick followed by the seam kick, on a specified face menu.
The oriented incidence maps include the step coefficient and sign. -/
def faceKick (curl : E →+ B) (scatter : B →+ E) : (E × B) →+ (E × B) where
  toFun := fun p =>
    let b := p.2 - curl p.1
    (p.1 + scatter b, b)
  map_zero' := by simp
  map_add' := by
    intro p q
    ext <;> simp [map_sub] <;> abel

structure Arms (V : Type*) where
  plus : V
  blank : V
  minus : V

def paired (b p : V) : Arms V := ⟨b + p, b, b - p⟩

/-- Real-valued signed heads can include oriented seam or face readings.
The final decoder can threshold, combine or discard their comparisons. -/
structure Exposure (V I O : Type*) [AddCommGroup V] where
  propagate : V →+ V
  launch : V
  head : I → V →+ ℝ
  decode : (I → ℝ × ℝ) → O

def advance (k : Exposure V I O) (drive : V) (x : Arms V) : Arms V :=
  ⟨k.propagate (x.plus + drive + k.launch),
   k.propagate (x.blank + drive),
   k.propagate (x.minus + drive - k.launch)⟩

theorem advance_paired (k : Exposure V I O) (drive b p : V) :
    advance k drive (paired b p) =
      paired (k.propagate (b + drive)) (k.propagate (p + k.launch)) := by
  unfold advance paired
  congr 1 <;> simp only [map_add, map_sub] <;> abel

/-- The local electric energy reading in the released quadratic convention. -/
noncomputable def energy (e : ℝ) : ℝ := e ^ 2 / 2

/-- Half the difference of the two squared-head readings measures the
background times the probe. Half their sum above the blank measures the
probe energy. Both identities retain the zero and reversed readings. -/
theorem energy_parity (b p : ℝ) :
    (energy (b+p) - energy (b-p)) / 2 = b*p ∧
    (energy (b+p) + energy (b-p)) / 2 - energy b = energy p := by
  constructor <;> unfold energy <;> ring

noncomputable def record (k : Exposure V I O) (x : Arms V) : O :=
  k.decode fun i =>
    let h := k.head i
    (h x.plus - h x.blank,
     (energy (h x.plus) + energy (h x.minus)) / 2 - energy (h x.blank))

theorem record_paired (k : Exposure V I O) (b p : V) :
    record k (paired b p) = k.decode (fun i => (k.head i p, energy (k.head i p))) := by
  apply congrArg k.decode
  funext i
  apply Prod.ext
  · simp [paired]
  · simp only [paired, map_add, map_sub]
    exact (energy_parity _ _).2

/-- A prefix stores the records in reverse acquisition order. Returning none parks the
apparatus for the rest of the finite comparison. -/
noncomputable def transcript (choose : List O → Option (Exposure V I O))
    (drive : List O → V) : ℕ → List O → Arms V → List O
  | 0, previous, _ => previous
  | n+1, previous, x =>
    match choose previous with
    | none => previous
    | some k =>
      let next := advance k (drive previous) x
      transcript choose drive n (record k next :: previous) next

/-- Every deterministic decision based on the isolated signed and even
energy records receives the same complete transcript in both sources.
This includes history-dependent pulse shaping, route choices and stops. -/
theorem adaptive_probe_transcript (choose : List O → Option (Exposure V I O))
    (drive₁ drive₂ : List O → V) (n : ℕ) (previous : List O) (b c p : V) :
    transcript choose drive₁ n previous (paired b p) =
    transcript choose drive₂ n previous (paired c p) := by
  induction n generalizing previous b c p with
  | zero => rfl
  | succ n ih =>
    cases h : choose previous with
    | none => simp [transcript, h]
    | some k =>
      simp only [transcript, h, advance_paired, record_paired]
      apply ih

/-- Two backgrounds can change the odd energy at a common read head.
The released overlapping fields give the indicated rational contact. -/
theorem overlap_odd_contrast (b : ℝ) :
    let odd := fun x p => (energy (x+p) - energy (x-p)) / 2
    odd (b-2/3) (1/3) - odd b (1/3) = -2/9 := by
  dsimp [energy]
  ring

assert_no_sorry advance_paired
assert_no_sorry adaptive_probe_transcript
assert_no_sorry energy_parity
assert_no_sorry overlap_odd_contrast

end OPH.EinsteinBranch.AdaptiveOpticalReadout
