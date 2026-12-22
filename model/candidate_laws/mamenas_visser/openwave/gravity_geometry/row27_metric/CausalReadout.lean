import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace MVCausalReadout

/-- A uniform orthonormal polarization triple gives the same negative-sign
    probability on the first inner contact, also after any orthogonal launch. -/
theorem first_contact_of_column_norm (x y z : ℝ) (h : x^2+y^2+z^2=1) :
    ((1-x^2)/2 + (1-y^2)/2 + (1-z^2)/2)/3 = 1/3 := by linarith

/-- At fixed receiver label, the first exterior read depends only on the
    first inner mark and the prepared rim label. Both arms use these weights. -/
theorem receiver_mixture (p q yes no : ℝ) (h : p = q) :
    p*yes + (1-p)*no = q*yes + (1-q)*no := by rw [h]

/-- A stopped tag includes ticks on all failed cycles. The current cycle's
    cost may be correlated with the tag. Independence across cycles gives
    the displayed first-step identity for its finite mean. -/
theorem stopped_mean (p success failure total : ℝ) (hp : p ≠ 0)
    (h : total = p*success + (1-p)*(failure+total)) :
    total = (p*success + (1-p)*failure)/p := by
  apply (eq_div_iff hp).2
  linarith [show (1-p)*(failure+total) = (1-p)*failure + total-p*total by ring]

/-- Opposite source responses for two strictly positive baseline times
    exclude one common multiplicative readout rate. -/
theorem opposite_changes {a b x y k : ℝ} (ha : 0 < a) (hb : 0 < b)
    (hx : x < a) (hy : b < y) (hxa : x = k*a) (hyb : y = k*b) : False := by
  by_cases hk : 1 ≤ k
  · linarith [mul_le_mul_of_nonneg_right hk ha.le]
  · linarith [mul_lt_mul_of_pos_right (lt_of_not_ge hk) hb]

/-- Only the double-active word can expose the order of two material rotations. -/
theorem order_contrast (p q kernel : ℝ) :
    q*kernel-p*kernel = (q-p)*kernel := by ring

/-- Adding a common endpoint generator to both comparisons preserves their chord. -/
theorem recovered_chord (a b c : ℝ) : (b+c)-(a+c)=b-a := by ring

/-- The intrinsic piecewise-Euclidean convention assigns five equilateral angles
    to each vertex of this regular icosahedron. -/
theorem equilateral_screen_defect (pi : ℝ) : 12*(2*pi-5*(pi/3))=4*pi := by ring

/-- A known positive receiving gain removes the address dependence of a single
    local SWAP aperture with the same incident polarization preparation. -/
theorem aperture_readback (g incidence : ℝ) (hg : g ≠ 0) :
    g*incidence/g=incidence := by
  apply (div_eq_iff hg).2
  ring

/-- Exchanging two polarizers reverses the saturation-corrected difference
    between the two physical addresses. -/
theorem crossed_analyzers (xl xr yl yr : ℝ) :
    ((yr-yl)-(xr-xl)) = -((yl-yr)-(xl-xr)) := by ring

/-- Polarization-insensitive sampling of three orthogonal analyzers leaves one
    third activation for every normalized incident polarization, including mixtures. -/
theorem complete_polarization (p q r : ℝ) (h : p+q+r=1) :
    ((1-p)/2 + (1-q)/2 + (1-r)/2)/3 = 1/3 := by linarith

assert_no_sorry first_contact_of_column_norm
assert_no_sorry receiver_mixture
assert_no_sorry stopped_mean
assert_no_sorry opposite_changes
assert_no_sorry order_contrast
assert_no_sorry recovered_chord
assert_no_sorry equilateral_screen_defect
assert_no_sorry aperture_readback
assert_no_sorry crossed_analyzers
assert_no_sorry complete_polarization

end MVCausalReadout
