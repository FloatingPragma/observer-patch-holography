import Std

namespace ReciprocalSeam.ModularRecovery

/-- Finite exact arithmetic. We write rational values in a common integer unit,
and report expectations multiplied by the number of cards. For modular scores
the two integers can instead count equal units of log-score contrast. -/
theorem recoveryScoreContrast (total wrong agreeScore disagreeScore : Int) :
    total * agreeScore - ((total-wrong)*agreeScore + wrong*disagreeScore)
      = wrong * (agreeScore-disagreeScore) := by
  simp only [Int.sub_mul, Int.mul_sub]
  omega

/-- Reversing the orientation changes the sign of an electric pulse. An
incorrect orientation witness therefore subtracts exactly one weighted pulse. -/
theorem mixedOrientation (right wrong charge : Int) :
    right * charge + wrong * (-charge) = (right-wrong)*charge := by
  rw [Int.sub_mul, Int.mul_neg]
  omega

/-- A defect supplies the difference from a reference. A common colour-custody
offset on the full word changes its electric value and that reference equally. -/
theorem referenceShift (q weak reference offset : Int) :
    (3*(q+offset)-weak) - (reference+3*offset) = (3*q-weak)-reference := by
  omega

/-- Exact recovery with the actual reference is possible for every candidate
coupling. This does not suppose that the independently calibrated weak unit is zero. -/
theorem exactForAnyCoupling (q weak : Int) :
    ∃ reference : Int, (3*q-weak)-reference = 0 := by
  exact ⟨3*q-weak, by omega⟩

/-- An independently bounded absolute reference IS sufficient. The uncertainty
of that reference adds to the error of the recovery-to-electric comparison. -/
theorem boundedAbsolute (q weak reference recoveryError referenceError : Int)
    (rlo : -recoveryError ≤ (3*q-weak)-reference)
    (rhi : (3*q-weak)-reference ≤ recoveryError)
    (zlo : -referenceError ≤ reference) (zhi : reference ≤ referenceError) :
    -(recoveryError+referenceError) ≤ 3*q-weak ∧
      3*q-weak ≤ recoveryError+referenceError := by
  omega

/-- If the error budget is below one independently known spacing of the
TESTED electric residual, the previous bounds determine the exact fraction. -/
theorem resolvedLattice (q weak reference recoveryError referenceError spacing k : Int)
    (rlo : -recoveryError ≤ (3*q-weak)-reference)
    (rhi : (3*q-weak)-reference ≤ recoveryError)
    (zlo : -referenceError ≤ reference) (zhi : reference ≤ referenceError)
    (grid : 3*q-weak = k*spacing) (spacing_pos : 0 < spacing)
    (resolution : recoveryError+referenceError < spacing) : 3*q=weak := by
  have h := boundedAbsolute q weak reference recoveryError referenceError rlo rhi zlo zhi
  by_cases hz : k = 0
  · simp [hz] at grid
    omega
  · by_cases hp : 0 < k
    · have hr : (1 : Int) ≤ k := by omega
      have step := Int.mul_le_mul_of_nonneg_right hr (by omega : 0 ≤ spacing)
      simp at step
      omega
    · have hl : k ≤ (-1 : Int) := by omega
      have step := Int.mul_le_mul_of_nonneg_right hl (by omega : 0 ≤ spacing)
      simp at step
      omega

/-- One appointment first kicks face readings using the current seam readings,
then drifts seam readings using the newly read faces. -/
def faceStep {E B : Type} (kick : E → B → B) (drift : B → E → E) (p : E × B) : E × B :=
  let b' := kick p.1 p.2
  (drift b' p.1, b')

def undoFace {E B : Type} (undoKick : E → B → B) (undoDrift : B → E → E)
    (p : E × B) : E × B :=
  let e := undoDrift p.2 p.1
  (e, undoKick e p.2)

/-- At fixed seam readings the kick adds a known function to every face.
At fixed new face readings the drift adds a known function to every seam.
Subtracting in reverse order recovers every recorded channel. -/
theorem restoreJoint {E B : Type} (kick unkick : E → B → B) (drift undrift : B → E → E)
    (undoB : ∀ e b, unkick e (kick e b) = b) (undoE : ∀ b e, undrift b (drift b e) = e)
    (p : E × B) : undoFace unkick undrift (faceStep kick drift p) = p := by
  cases p
  simp only [faceStep, undoFace, undoE, undoB]

def appointments {α : Type} (step : α → α) : Nat → α → α
  | 0, x => x
  | n + 1, x => step (appointments step n x)

/-- Equality of all jointly read electric and magnetic values at any later
finite appointment implies equality before the released evolution. -/
theorem initialAgreement {α : Type} (step undo : α → α) (restore : ∀ x, undo (step x) = x)
    (n : Nat) (x y : α) (h : appointments step n x = appointments step n y) : x = y := by
  induction n with
  | zero => exact h
  | succ n ih =>
    apply ih
    have back := congrArg undo h
    simpa only [appointments, restore] using back

/-- For two calibrated detector responses both to vanish at a common rational
colour coefficient k/n, the weak/colour response determinant must vanish. -/
theorem simultaneousNull (a b c d n k : Int) (nz : n ≠ 0)
    (first : n*a+k*b=0) (second : n*c+k*d=0) : a*d-b*c=0 := by
  have h : n*(a*d-b*c)=0 := by
    calc
      n*(a*d-b*c) = (n*a+k*b)*d - (n*c+k*d)*b := by grind
      _ = 0 := by rw [first,second]; simp
  exact (Int.mul_eq_zero.mp h).resolve_left nz

end ReciprocalSeam.ModularRecovery
