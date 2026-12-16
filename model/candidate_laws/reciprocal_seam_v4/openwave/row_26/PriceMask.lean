import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-! Finite consequences of the five-holder rows. The permutation expansion,
the identification of the real subspace for qubit inputs and the physical
preparations are external inputs from price_mask.py and test_price_mask.py.
The coordinates follow price_mask.json, with negative imaginary parts last.
Each L or P is the contrast of the sum or product of the two active signs
just before that visit. Lower probabilities refer to the stop after it. -/
noncomputable section
namespace ReciprocalSeam.PriceMask

structure Moments where
  a : ℝ
  b : ℝ
  c : ℝ
  d : ℝ
  e : ℝ
  f : ℝ
  x : ℝ
  y : ℝ
  z : ℝ

variable (u : Moments)

def anti := u.a + u.b + u.c - 2*(u.d + u.e + u.f)
def lower3 := -(u.x + u.y)/16
def lower4 := (8*u.a - 4*u.x - 20*u.y)/256
def L3 := (-2*u.d + 2*u.e)/16
def L4 := (10*u.d - 2*u.e - 4*u.f)/64
def L5 := (-22*u.d - 2*u.e + 20*u.f)/256
def P3 := (6*u.a + u.b + u.c + 4*u.x - 4*u.y + 2*u.z)/16
def P4 := (8*u.a + 2*u.b + 2*u.c - 14*u.x + 2*u.y + 8*u.z)/64
def P5 := (66*u.a + 23*u.b + 43*u.c + 100*u.x + 60*u.y + 66*u.z)/256
def P6 := (4*u.a - 40*u.b - 40*u.c - 26*u.x + 150*u.y + 44*u.z)/1024
def P7 := (-34*u.a + 21*u.b + 113*u.c - 592*u.x - 648*u.y - 50*u.z)/4096

/-- On the real moment subspace even two matched sign products suffice. -/
theorem qubit (hx : u.x = 0) (hz : u.z = 0) :
    lower4 u = P3 u / 4 - P4 u / 2 := by
  unfold lower4 P3 P4
  linarith

/-- The fourfold alternating sector is absent in dimension three. -/
theorem balance (h : anti u = 0) :
    88*lower4 u = 130*lower3 u + 11*P3 u - 22*P4 u + 32*P6 u +
      70*L3 u + 160*L4 u + 160*L5 u := by
  unfold anti at h
  unfold lower4 lower3 P3 P4 P6 L3 L4 L5
  linarith

/-- First lower signal at four, matching price distributions through five. -/
theorem sixth (h : anti u = 0) (early : lower3 u = 0)
    (a : P3 u = 0) (b : P4 u = 0) (c : L3 u = 0) (d : L4 u = 0)
    (e : L5 u = 0) : P6 u = 11*lower4 u/4 := by
  linarith [balance u h]

/-- The fifth-visit example in the receipt, before and after the next switch. -/
theorem witness :
    let v : Moments := ⟨72, -276, 204, 0, 0, 0, -21, 21, -96⟩
    anti v = 0 ∧ lower3 v = 0 ∧ L3 v = 0 ∧ L4 v = 0 ∧ L5 v = 0 ∧
    P3 v = 0 ∧ P4 v = 0 ∧ P5 v = 0 ∧
    lower4 v / (16*301) = 15/77056 ∧ P6 v / (16*301) = 165/308224 := by
  norm_num [anti, lower3, lower4, L3, L4, L5, P3, P4, P5, P6]

/-- A seventh matched price law leaves no moment, even without early
location data. The individual sign means need not be retained separately. -/
theorem seventh (h : anti u = 0)
    (s3 : L3 u = 0) (s4 : L4 u = 0) (s5 : L5 u = 0)
    (p3 : P3 u = 0) (p4 : P4 u = 0) (p5 : P5 u = 0)
    (p6 : P6 u = 0) (p7 : P7 u = 0) :
    u.a = 0 ∧ u.b = 0 ∧ u.c = 0 ∧ u.d = 0 ∧ u.e = 0 ∧ u.f = 0 ∧
    u.x = 0 ∧ u.y = 0 ∧ u.z = 0 := by
  simp only [anti, L3, L4, L5, P3, P4, P5, P6, P7] at *
  have hd : u.d = 0 := by linarith only [s3, s4, s5]
  have he : u.e = 0 := by linarith only [s3, hd]
  have hf : u.f = 0 := by linarith only [s4, hd, he]
  rw [hd, he, hf] at h
  refine ⟨?_, ?_, ?_, hd, he, hf, ?_, ?_, ?_⟩ <;>
    linarith only [h, p3, p4, p5, p6, p7]

assert_no_sorry qubit
assert_no_sorry balance
assert_no_sorry sixth
assert_no_sorry witness
assert_no_sorry seventh

end ReciprocalSeam.PriceMask
end
