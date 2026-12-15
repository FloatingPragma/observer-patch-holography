import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Real transport in a phase frame. x and y are the two marked-letter
amplitudes in that frame. A contact is (I+i Swap)/(1+i). The modular
calculation uses units of π/4, with phases identified modulo π. These
lemmas assume the calibrated one-mark experiment. -/

namespace ReciprocalSeam.RealSweep

noncomputable section

abbrev Z := ℝ × ℝ
def mul (a b : Z) : Z := (a.1*b.1-a.2*b.2, a.1*b.2+a.2*b.1)
def roll (p : Z) : Z := ((p.1+p.2)/2,(p.2-p.1)/2)
def turn (x y : Z) : Z := roll (x.1-y.2,x.2+y.1)

/-- Relative phase s i. Roll is the common factor (1−i)/2, so a unit
phase rolls by −π/4 and its modulus contributes the factor 1/√2. -/
theorem transport (p x y : Z) {s : ℝ} (sign : s^2=1) :
    let q := mul p (0,s)
    turn (mul p x) (mul q y) =
      mul (roll p) (x.1-s*y.1,x.2-s*y.2) ∧
    turn (mul q y) (mul p x) =
      mul (roll q) (y.1+s*x.1,y.2+s*x.2) := by
  dsimp [turn, roll, mul]
  constructor
  · apply Prod.ext <;> dsimp <;> ring
  · apply Prod.ext <;> dsimp
    · linear_combination -((p.1*x.1-p.2*x.2-p.1*x.2-p.2*x.1)/2)*sign
    · linear_combination -((p.1*x.1-p.2*x.2+p.1*x.2+p.2*x.1)/2)*sign

/-- The two real rows (1,−s) and (s,1) scaled by h stay orthonormal. -/
theorem real_rows {s h : ℝ} (sign : s^2=1) (norm : 2*h^2=1) :
    h^2+(-s*h)^2=1 ∧ (s*h)^2+h^2=1 ∧ h*(s*h)+(-s*h)*h=0 := by
  refine ⟨?_,?_,?_⟩
  · linear_combination h^2*sign + norm
  · linear_combination h^2*sign + norm
  · ring

def probability (v : Z) := v.1^2+v.2^2

/-- Conjugate inputs (1, ±i)/√2 in the incoming frame agree for all real
symmetric effects. With relative phase c+i d, the first output separates
them unless the cosine c is zero. -/
theorem conjugate_test (c d : ℝ) {h : ℝ} (norm : 2*h^2=1) :
    probability (turn (h,0) (mul (c,d) (0,h))) -
    probability (turn (h,0) (mul (c,d) (0,-h))) = -c := by
  dsimp [probability, turn, roll, mul]
  linear_combination (-c)*norm

def aligned (p q a b : ℤ) : Prop := ∃ k : ℤ, (q-b)-(p-a)=2+4*k

/-- For a rooted tree add a fresh child with b earlier contacts, given
a parent's assigned phase p and a earlier contacts. -/
theorem extend_edge (p a b : ℤ) : aligned p (p-a+b+2) a b := by
  exact ⟨0, by ring⟩

/-- Between occurrences of the same edge the two contact counts increase
by u and v. In identical repeated sweeps those are the endpoint degrees. -/
theorem repeat_edge {p q a b : ℤ} (first : aligned p q a b) (u v : ℤ) :
    aligned p q (a+u) (b+v) ↔ 4 ∣ u-v := by
  obtain ⟨k,hk⟩ := first
  constructor
  · rintro ⟨m,hm⟩
    exact ⟨m-k, by linarith⟩
  · rintro ⟨t,ht⟩
    exact ⟨k+t, by linarith⟩

assert_no_sorry transport
assert_no_sorry real_rows
assert_no_sorry conjugate_test
assert_no_sorry extend_edge
assert_no_sorry repeat_edge

end

end ReciprocalSeam.RealSweep
