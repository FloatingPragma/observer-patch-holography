import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Independent station clocks. Normalize the range C to B+ to 3728.
The measured stops and the concatenated paths are checked by certificate.py. -/

namespace V5ClockGap

/-- The only clock shape comparison is internal to one A chain. -/
theorem firstThree (a0 a3 a7455 c0 c7456 p3728 m3729 a d : ℝ)
    (h0 : c0-a0 < a) (h1 : a7455+a ≤ c7456)
    (h2 : p3728-c0 < 3728) (h3 : c7456-p3728 < 3728)
    (h4 : 3728-d ≤ m3729-a3) (h5 : 3728-d ≤ a7455-m3729)
    (shape : 7455*(a3-a0) ≥ (982/1000)*3*(a7455-a0)) :
    1472/1000 < d := by linarith

/-- The two directed comparisons use the same A and C events. Offsets cancel. -/
theorem crossed (p0 p7456 a3728 c3728 r s d : ℝ)
    (h0 : c3728-p0 < 3728) (h1 : p7456-c3728 < 3728)
    (h2 : 3728-d+r+s ≤ a3728-p0)
    (h3 : 3728-d+r+s ≤ p7456-a3728) :
    r+s < d := by linarith

/-- A round trip through the B spokes repeated on the local chains. -/
theorem spoke (p0 p7456 c3728 r s : ℝ) (hs : 0 ≤ s)
    (h0 : c3728-p0 < 3728) (h1 : p7456-c3728 < 3728)
    (h2 : 2*3727*r + 2*s ≤ p7456-p0) :
    r ≤ 1001/1000 := by linarith

/-- The same triad gives a small mean ray at C and a bounded chord at B. -/
theorem bounds (g k : ℝ) (hg : g < 0) (unit : 5*g^2=1)
    (hm : 3*k^2=1+2*g) : -45/100 ≤ g ∧ k ≤ 188/1000 := by
  have low : -45/100 ≤ g := by nlinarith
  have high : g ≤ -4472/10000 := by
    by_contra! h
    nlinarith [mul_neg_of_neg_of_pos hg (sub_pos.mpr h)]
  exact ⟨low, by nlinarith⟩

theorem impossible (d r s D g : ℝ) (hr : 0 ≤ r) (hs : 0 ≤ s)
    (hr' : r ≤ 1001/1000) (hs' : s ≤ 1001/1000) (hg : -45/100 ≤ g)
    (chord : D^2=r^2+s^2-2*r*s*g)
    (proj : d ≤ D+188/1000)
    (crossed : r+s < d) (firstThree : 1472/1000 < d) : False := by
  have h0 : (d-188/1000)^2 ≤ D^2 := by
    nlinarith [mul_nonneg (show 0 ≤ D-(d-188/1000) by linarith)
      (show 0 ≤ D+(d-188/1000) by linarith)]
  have h1 := mul_nonneg (mul_nonneg hr hs) (sub_nonneg.mpr hg)
  have h2 := mul_nonneg (sub_nonneg.mpr hr') (sub_nonneg.mpr hs')
  have h3 := mul_nonneg (sub_nonneg.mpr crossed.le)
    (show 0 ≤ d+(r+s)-(11/10)*(1001/1000) by linarith)
  nlinarith

assert_no_sorry firstThree
assert_no_sorry crossed
assert_no_sorry spoke
assert_no_sorry bounds
assert_no_sorry impossible
end V5ClockGap
