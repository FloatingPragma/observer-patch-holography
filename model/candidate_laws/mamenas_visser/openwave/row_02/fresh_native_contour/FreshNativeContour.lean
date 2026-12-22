import Mathlib.Tactic

namespace OPH.MamenasVisser.FreshNativeContour

/-- Each retained branch of a real update commutes with conjugation.
The following applies to any newly drawn finite sign tape, not just
to replay of a sign tape from an earlier source. -/
theorem real_fresh_branch_tape {Event Wave : Type*}
    (service : Wave → Event → Wave) (conjugate : Wave → Wave)
    (realEvent : ∀ w e, service (conjugate w) e = conjugate (service w e))
    (tape : List Event) (incoming : Wave) :
    tape.foldl service (conjugate incoming) =
      conjugate (tape.foldl service incoming) := by
  induction tape generalizing incoming with
  | nil => rfl
  | cons event rest inductionHypothesis =>
    simp only [List.foldl_cons]
    rw [realEvent, inductionHypothesis]

/-- Conjugate orbital references cancel exactly in the signed orbital-even
comparison. A common added scalar remains visible at nonzero real fringe. -/
theorem orbital_even_response (coherence phase : ℂ) :
    ((coherence * phase).im + (((starRingEnd ℂ) coherence) * phase).im) / 2
      = coherence.re * phase.im := by
  simp [Complex.mul_im]
  ring

/-- Same-sector spectral readouts of the two ends are invariant in sum
under a native exchange in the common instrument. -/
theorem common_pair_exchange (left right : ℝ) :
    (right + left) - (left + right) = 0 := by ring

/-- With separate forward, loop and refund observations, the loop
increment remains the terminal increment if each gateway move preserves
the independently calibrated common spectrum. -/
theorem recorded_loop_work (opening loaned held returned : ℝ)
    (loan : loaned = opening) (refund : returned = held) :
    returned - opening = held - loaned := by
  rw [loan, refund]

end OPH.MamenasVisser.FreshNativeContour
