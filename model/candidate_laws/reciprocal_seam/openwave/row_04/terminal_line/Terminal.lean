import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Scalar implications of the terminal electric detector. -/
namespace ReciprocalSeam.OW04.TerminalLine

theorem high (s d h t : ℝ) (hd : d ≤ h) (hh : 0 ≤ h)
    (ht : d*h+t < h^2) (hs : s^2 ≤ d*s+t) : s ≤ h := by
  by_contra! h'
  have p := mul_nonneg (sub_nonneg.mpr (le_of_lt h'))
    (show 0 ≤ s+h-d by linarith)
  linarith

theorem combine (lo hi a b c : ℝ)
    (h : a + 25*c^2/2 ≤ 9*lo^2/25)
    (k : b ≤ 7*hi^2/25) :
    a + 2*c*hi + b ≤ 9*(lo^2+hi^2)/25 := by
  linarith [sq_nonneg (25*c-2*hi)]

theorem young (x y e t : ℝ) (ht : 0 < t) :
    2*e*x*y ≤ t*y^2 + e^2/t*x^2 := by
  apply le_of_mul_le_mul_left _ ht
  have h := mul_div_cancel₀ (e^2) (ne_of_gt ht)
  have eq := congrArg (fun w : ℝ => w*x^2) h
  dsimp at eq
  linarith [sq_nonneg (t*y-e*x)]


theorem certify (s q b t p u : ℝ)
    (hs : s ≤ q*p + b*(1-p) + t*(1-p) + u*p)
    (hd : 0 < q-b-t+u) :
    (s-b-t)/(q-b-t+u) ≤ p := by
  rw [div_le_iff₀ hd]
  linarith

assert_no_sorry high
assert_no_sorry combine
assert_no_sorry young
assert_no_sorry certify
end ReciprocalSeam.OW04.TerminalLine
