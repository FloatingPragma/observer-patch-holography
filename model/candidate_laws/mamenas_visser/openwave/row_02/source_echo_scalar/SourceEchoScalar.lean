import Mathlib.Tactic

namespace OPH.MamenasVisser.SourceEchoScalar

/-- The tape switch for two complementary sign projections is its
own inverse on the full retained pair of tape alternatives. -/
theorem two_sign_tape_switch {A : Type*} [AddCommGroup A] (p q : A →+ A)
    (pp : ∀ x, p (p x) = p x) (qq : ∀ x, q (q x) = q x)
    (pq : ∀ x, p (q x) = 0) (qp : ∀ x, q (p x) = 0)
    (total : ∀ x, p x + q x = x) (a b : A) :
    p (p a + q b) + q (q a + p b) = a ∧
      q (p a + q b) + p (q a + p b) = b := by
  constructor
  · simp only [map_add, pp, qq, pq, qp, add_zero]
    exact total a
  · simp only [map_add, pp, qq, pq, qp, zero_add]
    simpa [add_comm] using total b

/-- An adjoint that is an exact left inverse of the complete taped
operation restores every readable quantity of the incoming preparation. -/
theorem exact_echo_preserves_readout {A B M : Type*} (forward : A → B) (inverse : B → A)
    (closed : Function.LeftInverse inverse forward) (read : A → M) (input : A) :
    read (inverse (forward input)) = read input := by
  rw [closed input]

/-- A phase or operation outside the canceled block is evaluated on its
actual new input and survives exact restoration. -/
theorem outside_signal_survives {A B : Type*} (forward : A → B) (inverse : B → A)
    (closed : Function.LeftInverse inverse forward) (signal : A → A) (input : A) :
    inverse (forward (signal input)) = signal input :=
  closed (signal input)

/-- A copied tape separates amplitudes in the environment. Their squared
magnitudes omit the interference term of the coherent inverse. -/
theorem copied_tape_loses_cross_term (a b : ℂ) :
    Complex.normSq (a + b) - Complex.normSq a - Complex.normSq b
      = 2 * (a.re * b.re + a.im * b.im) := by
  simp [Complex.normSq_apply]
  ring

/-- Returning a spectral sum before accepting an extra refund and
preserving it at refund are distinct premises of the energy closure. -/
theorem verified_echo_and_refund (entry restored refunded : ℝ)
    (echo : restored = entry) (refund : refunded = restored) :
    refunded - entry = 0 := by
  rw [refund, echo, sub_self]

end OPH.MamenasVisser.SourceEchoScalar
