import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

/-! Finite implications for ordinary shared services at zero port charge. -/
namespace MamenasVisser.NativeSignal

/-- Both the sum and the commutator of antipodal port generators vanish. -/
theorem antipodalTerms {A : Type*} [Ring A] (x : A) :
    x + (-x) = 0 ∧ x * (-x) - (-x) * x = 0 := by simp

/-- A local cell record may wait or cross one external contact per sweep. -/
inductive Reach {V : Type*} (contact : V → V → Prop) (source : V) : ℕ → V → Prop
  | start : Reach contact source 0 source
  | wait {n x} : Reach contact source n x → Reach contact source (n+1) x
  | cross {n x y} : Reach contact source n x → contact x y → Reach contact source (n+1) y

theorem finiteFront {V : Type*} {contact : V → V → Prop} {s : V} (d : V → ℕ)
    (zero : d s = 0) (step : ∀ x y, contact x y → d y ≤ d x + 1)
    {n : ℕ} {v : V} (hit : Reach contact s n v) : d v ≤ n := by
  induction hit with
  | start => omega
  | wait _ ih => omega
  | cross _ edge ih => exact (step _ _ edge).trans (Nat.succ_le_succ ih)

/-- Equality of outside readings on every shared innovation tape gives equality
of the probability of every receiver decision on the same tapes. -/
theorem sameReceiver {S X : Type*} [Fintype S] (w : S → ℝ) (a b : S → X)
    (read : X → ℝ) (outside : ∀ s, a s = b s) :
    ∑ s, w s * read (a s) = ∑ s, w s * read (b s) := by simp only [outside]

/-- All possibly reached ports for a many-port launch lie in a union of
the original contact components incident on its source ports. -/
theorem cellSourceCut {V : Type*} (inside : V → Prop) (incident : V → V → Prop)
    (component : V → V → Prop) (target : V)
    (h : ∀ v, inside v → ∀ u, incident v u → ¬ component u target) :
    ¬ ∃ v u, inside v ∧ incident v u ∧ component u target := by
  rintro ⟨v, u, hv, hu, hc⟩
  exact h v hv u hu hc

/-- A source may inject across a boundary contact and a remote observer may read
a final shared gateway sign. Count both extra links around a material component. -/
theorem lastPublicMark {attach span last cells distance : ℕ} (first : attach ≤ 1)
    (connectedSpan : span < cells) (posted : last ≤ 1)
    (triangle : distance ≤ attach + span + last) : distance ≤ cells+1 := by omega

/-- If each local service preserves agreement outside the incident components,
the two records agree there after any number of services, including repeated emission. -/
theorem allServicesAgree {S I : Type*} (agree : S → S → Prop) (step : I → S → S)
    (preserve : ∀ i a b, agree a b → agree (step i a) (step i b))
    (tape : List I) {a b : S} (initial : agree a b) :
    agree (tape.foldl (fun s i => step i s) a) (tape.foldl (fun s i => step i s) b) := by
  induction tape generalizing a b with
  | nil => exact initial
  | cons i rest ih => exact ih (preserve i a b initial)

/-- Both single-port energy marginal distributions are fixed by this transfer. -/
theorem fixedMarginals (a b c d t : ℝ) :
    (a+t)+(b-t)=a+b ∧ (c-t)+(d+t)=c+d ∧
    (a+t)+(c-t)=a+c ∧ (b-t)+(d+t)=b+d := by
  constructor <;> [ring; constructor <;> [ring; constructor <;> ring]]

/-- A receiver need only read its own record. Conditional acquisition in each
source pair predicts the change of its mean under an independently mixed source. -/
theorem capReceiver (a b c d u v w x t : ℝ) :
    ((a+t)*u+(b-t)*v+(c-t)*w+(d+t)*x) -
    (a*u+b*v+c*w+d*x) = t*(u-v-w+x) := by ring

/-- Apply the same implication to the bulk-normalized, one-sign record
with all its measured weight on the common middle line. -/
theorem collarResponse (c t : ℝ) :
    (c-t)*(-Real.log 2) - c*(-Real.log 2) = t*Real.log 2 := by ring

/-- Receiver readout at a fixed probe setting under the four enrolled energy pairs. -/
noncomputable def sourceRead (t : ℝ) (q : Fin 4 → ℝ) : ℝ :=
  (4/9+t)*q 0 + (2/9-t)*q 1 + (2/9-t)*q 2 + (1/9+t)*q 3

/-- At each deadline independently toggle the remote probe at fixed collar.
Changing the collar mixture weights only reweights these four causal contrasts. -/
theorem independentProbeTransfer (on off : Fin 4 → ℝ) :
    (sourceRead (1/24) on - sourceRead (1/24) off) -
    (sourceRead (-(1/24)) on - sourceRead (-(1/24)) off) =
    ((on 0 - off 0) - (on 1 - off 1) - (on 2 - off 2) + (on 3 - off 3))/12 := by
  unfold sourceRead
  ring

/-- The ideal contrast when the probe only adds a receipt on the quiet source pair. -/
theorem quietPairOnly (on off : Fin 4 → ℝ) (h0 : on 0 = off 0) (h1 : on 1 = off 1)
    (h2 : on 2 - off 2 = 1) (h3 : on 3 = off 3) :
    (sourceRead (1/24) on - sourceRead (1/24) off) -
    (sourceRead (-(1/24)) on - sourceRead (-(1/24)) off) = -(1/12) := by
  rw [independentProbeTransfer, h0, h1, h2, h3]
  ring

/-- One scale conversion must give the same distance at every equivalent launch. -/
theorem repeatableDistance {time₁ time₂ slope offset : ℝ} (h : time₁ = time₂) :
    slope*time₁+offset = slope*time₂+offset := by rw [h]

/-- Each sweep selects its actual forward or reverse order by local service parity.
The material, the entire observer log and the clock can all be included in X. -/
def runAt {X I : Type*} (sweep : ℕ → X → I → X) : List I → ℕ → X → X
  | [], _, x => x
  | i :: rest, start, x => runAt sweep rest (start + 1) (sweep (start % 2) x i)

/-- When the quiet material is the same at release, any even change of release
date preserves the complete comparison history on the same native innovation tape. -/
theorem sameParityTravel {X I : Type*} (sweep : ℕ → X → I → X)
    (tape : List I) (start k : ℕ) (x : X) :
    runAt sweep tape (start + 2*k) x = runAt sweep tape start x := by
  induction tape generalizing start x with
  | nil => rfl
  | cons i rest ih =>
    simp only [runAt]
    have hp : (start + 2*k) % 2 = start % 2 := by omega
    have hs : start + 2*k + 1 = (start + 1) + 2*k := by omega
    rw [hp, hs, ih]

assert_no_sorry antipodalTerms
assert_no_sorry finiteFront
assert_no_sorry sameReceiver
assert_no_sorry cellSourceCut
assert_no_sorry lastPublicMark
assert_no_sorry allServicesAgree
assert_no_sorry fixedMarginals
assert_no_sorry capReceiver
assert_no_sorry collarResponse
assert_no_sorry independentProbeTransfer
assert_no_sorry quietPairOnly
assert_no_sorry repeatableDistance
assert_no_sorry sameParityTravel

end MamenasVisser.NativeSignal
