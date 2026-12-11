import Lean

/-!
Equality of complete unnormalised detector records for any finite adaptive
sequence on a conserved inventory. Each sector includes the stock, its
compensator, fields, clocks, work registers and quantum references. One
matrix per unresolved environment outcome represents a general instrument.
All coherently interfering alternatives within a matrix must receive the
same phase. A registered gate acting differently between two controlled
dwell paths need not satisfy this hypothesis.
-/
namespace ReciprocalSeam.ElectronWeighing

variable {R : Type} [Lean.Grind.CommRing R]

abbrev Amplitude (R : Type) := R × R

def mul (a b : Amplitude R) : Amplitude R :=
  (a.1*b.1 - a.2*b.2, a.1*b.2 + a.2*b.1)

def bar (a : Amplitude R) : Amplitude R := (a.1, -a.2)

def unitPhase (a : Amplitude R) : Prop := a.1*a.1 + a.2*a.2 = 1

theorem kraus_product_phase (z a b : Amplitude R) (hz : unitPhase z) :
    mul (mul z a) (bar (mul z b)) = mul a (bar b) := by
  rcases z with ⟨u,v⟩
  rcases a with ⟨p,q⟩
  rcases b with ⟨r,s⟩
  simp only [unitPhase] at hz
  apply Prod.ext <;> simp only [mul, bar] <;> grind

def sumA {α : Type} (f : α → Amplitude R) : List α → Amplitude R
  | [] => (0,0)
  | x :: xs =>
    let tail := sumA f xs
    ((f x).1+tail.1, (f x).2+tail.2)

/-- s indexes total-inventory sectors with incoherent inter-sector mixing.
Within each sector both off-diagonal density entries and entangled
references are retained. The trace of an outcome branch is its probability. -/
abbrev Blocks (s i R : Type) := s → i → i → Amplitude R

/-- k indexes hidden Kraus outcomes. Partial output matrices can be padded
to one finite chart by using zero entries. -/
def step {s i k : Type} (basis : List i) (hidden : List k)
    (K : s → k → i → i → Amplitude R) (ρ : Blocks s i R) : Blocks s i R :=
  fun n a b => sumA (fun e => sumA (fun p => sumA (fun q =>
    mul (mul (K n e a p) (bar (K n e b q))) (ρ n p q)) basis) basis) hidden

theorem same_conditional_density {s i k : Type} (basis : List i) (hidden : List k)
    (K : s → k → i → i → Amplitude R) (ρ : Blocks s i R)
    (phase : s → k → Amplitude R) (hphase : ∀ n e, unitPhase (phase n e)) :
    step basis hidden (fun n e a p => mul (phase n e) (K n e a p)) ρ =
    step basis hidden K ρ := by
  funext n a b
  unfold step
  apply congrArg (fun f => sumA f hidden)
  funext e
  apply congrArg (fun f => sumA f basis)
  funext p
  apply congrArg (fun f => sumA f basis)
  funext q
  rw [kraus_product_phase (phase n e) (K n e a p) (K n e b q) (hphase n e)]

/-- The policy sees the previous public outcomes in most-recent-first order.
A trace can end at any prefix. It includes refusals, contact-off records
and terminal comparisons when those are outcomes of the chosen instrument. -/
def transcript {σ a o : Type} (advance : a → o → σ → σ)
    (policy : List o → a) (state : σ) (past : List o) : List o → σ
  | [] => state
  | out :: next => transcript advance policy (advance (policy past) out state) (out :: past) next

/-- A record-conditioned choice of aperture, joint meter or clock setting
cannot distinguish the two instruments if the offset is a unit scalar for
each resolved sector and each hidden outcome of every admitted booking. -/
theorem all_finite_joint_records {s i k a o : Type} (basis : List i) (hidden : List k)
    (K : a → o → s → k → i → i → Amplitude R)
    (phase : a → o → s → k → Amplitude R)
    (hphase : ∀ cmd out n e, unitPhase (phase cmd out n e))
    (policy : List o → a) (ρ : Blocks s i R) (past record : List o) :
    transcript (fun cmd out => step basis hidden
      (fun n e a p => mul (phase cmd out n e) (K cmd out n e a p)))
      policy ρ past record =
    transcript (fun cmd out => step basis hidden (K cmd out)) policy ρ past record := by
  induction record generalizing ρ past with
  | nil => rfl
  | cons out next ih =>
    simp only [transcript]
    rw [same_conditional_density basis hidden (K (policy past) out) ρ
        (phase (policy past) out) (hphase (policy past) out)]
    apply ih

/-- For a calibrated ideal two-arm reunion the two signed quadratures
recover the real and imaginary parts of a*conj(b). Both equal their
common-dwell values precisely when the two phase factors coincide.
Different physical durations can still alias to the same phase factor. -/
theorem unequal_dwell_test (a b : Amplitude R) (hb : unitPhase b) :
    mul a (bar b) = (1,0) ↔ a = b := by
  rcases a with ⟨x,y⟩
  rcases b with ⟨u,v⟩
  simp only [unitPhase] at hb
  constructor
  · intro h
    have h' := congrArg (fun w : Amplitude R => mul w (u,v)) h
    apply Prod.ext <;> simp only [mul, bar] at * <;> grind
  · rintro h
    have hr := congrArg Prod.fst h
    have hi := congrArg Prod.snd h
    apply Prod.ext <;> simp only [mul, bar] at * <;> grind

end ReciprocalSeam.ElectronWeighing
