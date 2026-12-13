import Mathlib.Data.Int.Basic
import Mathlib.Tactic.Ring

/-! On one closed six-cycle, track the residual circulation x and the
magnetic reading b as integers divided by d. On a wait the common
denominator is multiplied by nine. Each exchange is a parked translation
between fully screened placements with integral turn k. -/

namespace ReciprocalSeam.Row02.Transport

inductive Reach : ℤ → ℤ → ℤ → ℤ → Prop
  | start : Reach 0 0 1 0
  | exchange {x b d w : ℤ} (k : ℤ) (h : Reach x b d w) :
      Reach (x + d*k) b d (w+k)
  | step {x b d w : ℤ} (h : Reach x b d w) :
      Reach (3*x+3*b) (9*b-18*x) (9*d) w

theorem parity {x b d w : ℤ} (r : Reach x b d w) :
    ∃ a t u : ℤ, x = w + 2*a ∧ b = 2*t ∧ d = 1 + 2*u := by
  induction r with
  | start => exact ⟨0, 0, 0, rfl, rfl, rfl⟩
  | exchange k _ ih =>
    obtain ⟨a,t,u,hx,hb,hd⟩ := ih
    exact ⟨a+u*k,t,u,by rw [hx,hd]; ring,hb,hd⟩
  | @step x b d w _ ih =>
    obtain ⟨a,t,u,hx,hb,hd⟩ := ih
    exact ⟨a+x+3*t,9*t-9*x,4+9*u,by rw [hx,hb]; ring,by rw [hb]; ring,by rw [hd]; ring⟩

theorem no_charge_return {b d : ℤ} (r : Reach 0 b d 3) : False := by
  obtain ⟨a,_,_,hx,_⟩ := parity r
  omega

end ReciprocalSeam.Row02.Transport
