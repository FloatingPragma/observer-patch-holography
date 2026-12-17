import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.Field.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Observer records at a finite number of matched appointments.
The geometric hypothesis below is the affine-plane reading on one
candidate normal. The measured range minors rule out constant readings
in every direction of the three-dimensional span. -/
namespace ReciprocalSeamV4.PaceTrack

/-- A repeated marker forces the drift along any putative plane
normal to vanish, even when the positive clock gaps are unknown. -/
theorem repeated {I S : Type*} (p : I → S) (clock : I → ℝ)
    (normal : S → ℝ) (base drift : ℝ)
    (fit : ∀ i, normal (p i) = base + drift * clock i)
    {i j : I} (again : p i = p j) (later : clock i < clock j) :
    drift = 0 ∧ ∀ k, normal (p k) = base := by
  have h := fit i
  rw [again, fit j] at h
  have d : drift = 0 := by
    rcases mul_eq_zero.mp (show drift * (clock j - clock i) = 0 by
      rw [mul_sub]; linarith) with hd | ht
    · exact hd
    · linarith
  exact ⟨d, fun k => by simp [fit k,d]⟩

/-- A shared range basis and two affine clock readings fix each component
of the transformed secant, including the change of moving origin. -/
theorem velocity (x y b v shift t u rate : ℝ) (ht : t < u) (hr : 0 < rate) :
    ((y+shift+u*v) - (x+shift+t*v)) /
      ((b+u*rate)-(b+t*rate)) =
    ((y-x)/(u-t)+v)/rate := by
  have h : u-t ≠ 0 := ne_of_gt (sub_pos.mpr ht)
  have h' : rate ≠ 0 := ne_of_gt hr
  rw [show (b+u*rate)-(b+t*rate) = (u-t)*rate by ring]
  field_simp
  ring

/-- A binomial second difference is independent of translation and
of a constant change in velocity at equal return gaps. -/
theorem drift_free (x y z a t h v : ℝ) :
    (z+a+(t+2*h)*v)-2*(y+a+(t+h)*v)+(x+a+t*v) = z-2*y+x := by ring

/-- Distinct-mode products determine the missing magnitude. Apply to
positive absolute values of the three recovered coefficients. -/
theorem amplitude (a b c : ℝ) (hb : 0 < b) (hc : 0 < c) :
    (a*b)*(a*c)/(b*c) = a^2 := by
  field_simp

/-- The two-appointment record supplies one joint probability and
three successive conditionals for the five-appointment comparison. -/
theorem five (p q r s a b c d : ℝ) (hq : 0 < q) (hr : 0 < r) (hs : 0 < s) :
    (p*a) * ((q*b)/q) * ((r*c)/r) * ((s*d)/s) = p*a*b*c*d := by
  field_simp

/-- An unavailable cut on a tree can hide either endpoint. -/
theorem lost {X R : Type*} (record : X → R) (x y : X)
    (same : record x = record y) (diff : x ≠ y) :
    ¬ ∃ read : R → X, ∀ z, read (record z) = z := by
  rintro ⟨read,h⟩
  exact diff ((h x).symm.trans ((congrArg read same).trans (h y)))

assert_no_sorry repeated
assert_no_sorry velocity
assert_no_sorry drift_free
assert_no_sorry amplitude
assert_no_sorry five
assert_no_sorry lost
end ReciprocalSeamV4.PaceTrack
