import Mathlib.Tactic

/-! The input counts are audited on each receiver by read.py. These identities
apply to the specified six transfers and scalar endpoint responses. -/

namespace OPH.ThreeReceiverTimes

/-- Means conditioned on the 24 deliveries in each incoming direction.
A catcher may assign its own real reading to each of its local gates. -/
noncomputable def early (f : ℕ → ℝ) : ℝ :=
  (21 * f 3 + f 5 + f 7 + f 9) / 24

noncomputable def late (f : ℕ → ℝ) : ℝ :=
  (8 * f 3 + 11 * f 5 + 3 * f 7 + f 9 + f 11) / 24

theorem local_order (f : ℕ → ℝ) (hf : StrictMono f) :
    early f < late f := by
  have h1 : f 3 < f 5 := hf (by decide)
  have h2 : f 5 < f 7 := hf (by decide)
  have h3 : f 7 < f 9 := hf (by decide)
  have h4 : f 9 < f 11 := hf (by decide)
  unfold early late
  linarith

/-- The instruments at A, B and C may each have a different graduation.
For each catcher the same graduation is used on both incoming directions. -/
theorem three_local_clocks (a b c : ℕ → ℝ)
    (ha : StrictMono a) (hb : StrictMono b) (hc : StrictMono c) :
    early a + early b + early c < late a + late b + late c := by
  linarith [local_order a ha, local_order b hb, local_order c hc]

/-- Additive source delays, reciprocal pair transit and detector delays. -/
theorem reciprocal_mean_sum (sa sb sc ab bc ca da db dc : ℝ) :
    (sa + ab + db) + (sb + bc + dc) + (sc + ca + da) =
    (sb + ab + da) + (sc + bc + db) + (sa + ca + dc) := by ring

/-- A common absolute error allowance on every calibrated directional mean. -/
theorem required_allowance (a b c x y z e : ℝ)
    (h : a+b+c = x+y+z)
    (ha : |a-7/2| ≤ e) (hb : |b-7/2| ≤ e) (hc : |c-7/2| ≤ e)
    (hx : |x-5| ≤ e) (hy : |y-5| ≤ e) (hz : |z-5| ≤ e) :
    3/4 ≤ e := by
  rw [abs_le] at ha hb hc hx hy hz
  linarith [ha.2, hb.2, hc.2, hx.1, hy.1, hz.1]

/-- At any common transform parameter the scalar endpoint factors cancel in
the two cycle products. This is also valid when some gains vanish. -/
theorem reciprocal_product (sa sb sc ab bc ca da db dc : ℝ) :
    (sa * ab * db) * (sb * bc * dc) * (sc * ca * da) =
    (sb * ab * da) * (sc * bc * db) * (sa * ca * dc) := by ring

end OPH.ThreeReceiverTimes
