import Mathlib.Tactic

namespace OPH.MamenasVisser.Recapture

/-- Each activated charged meter keeps its own clock gap. If the reservoir is
    passive and nonnegative, the two deposits must fit within the donor budget. -/
theorem two_paid_gaps {input mid residual gapA gapB : ℝ}
    (stepA : input = gapA + mid) (stepB : mid = gapB + residual)
    (nonnegative : 0 ≤ residual) : gapA + gapB ≤ input := by linarith

/-- Measured enclosures suffice to exclude two consecutive up records.
    The upper and lower endpoints can come from separate calibrated readers. -/
theorem two_up_excluded {input mid residual gapA gapB upper lowerA lowerB : ℝ}
    (stepA : input = gapA + mid) (stepB : mid = gapB + residual)
    (nonnegative : 0 ≤ residual) (budget : input ≤ upper)
    (a : lowerA ≤ gapA) (b : lowerB ≤ gapB) (shortage : upper < lowerA + lowerB) :
    False := by
  have h := two_paid_gaps stepA stepB nonnegative
  linarith

def branchWord {Ω X : Type*} (update : Ω → X → X) : List Ω → X → X
  | [], x => x
  | o :: rest, x => branchWord update rest (update o x)

/-- An embedding which preserves every individual branch and terminal reader
    preserves their complete sequential records, including the first refusal.
    In the application X,Y hold unnormalised branch weights. -/
theorem embedded_transcript {Ω X Y R : Type*}
    (stepX : Ω → X → X) (stepY : Ω → Y → Y) (embed : X → Y)
    (readX : X → R) (readY : Y → R)
    (intertwine : ∀ o x, stepY o (embed x) = embed (stepX o x))
    (terminal : ∀ x, readY (embed x) = readX x)
    (word : List Ω) (x : X) :
    readY (branchWord stepY word (embed x)) = readX (branchWord stepX word x) := by
  induction word generalizing x with
  | nil => exact terminal x
  | cons o rest ih =>
    simp only [branchWord, intertwine]
    exact ih (stepX o x)

end OPH.MamenasVisser.Recapture
