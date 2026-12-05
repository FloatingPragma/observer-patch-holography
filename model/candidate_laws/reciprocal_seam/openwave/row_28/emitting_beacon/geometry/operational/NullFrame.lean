import Mathlib

namespace OPH.NullFrameControl

/-!
Finite metric coefficient identities for an independently calibrated
null and proper-clock frame. This does not certify the native signals.
-/

theorem diagonal_from_opposite_nulls (t u tu : ℝ)
    (hleft : t + u - 2 * tu = 0) (hright : t + u + 2 * tu = 0) :
    u = -t ∧ tu = 0 := by
  constructor <;> linarith

theorem shear_from_mixed_null (t u v tu tv uv : ℝ)
    (hu : u = -t) (hv : v = -t) (htu : tu = 0) (htv : tv = 0)
    (h345 : 25 * t + 9 * u + 16 * v + 30 * tu + 40 * tv + 24 * uv = 0) :
    uv = 0 := by
  linarith

theorem book_normalized_affine_frame
    (t x y z tx ty tz xy xz yz : ℝ)
    (hclock : t = -1)
    (hx0 : t + x - 2 * tx = 0) (hx1 : t + x + 2 * tx = 0)
    (hy0 : t + y - 2 * ty = 0) (hy1 : t + y + 2 * ty = 0)
    (hz0 : t + z - 2 * tz = 0) (hz1 : t + z + 2 * tz = 0)
    (hxy : 25 * t + 9 * x + 16 * y + 30 * tx + 40 * ty + 24 * xy = 0)
    (hxz : 25 * t + 9 * x + 16 * z + 30 * tx + 40 * tz + 24 * xz = 0)
    (hyz : 25 * t + 9 * y + 16 * z + 30 * ty + 40 * tz + 24 * yz = 0) :
    x = 1 ∧ y = 1 ∧ z = 1 ∧ tx = 0 ∧ ty = 0 ∧ tz = 0 ∧
    xy = 0 ∧ xz = 0 ∧ yz = 0 := by
  obtain ⟨hx, htx⟩ := diagonal_from_opposite_nulls t x tx hx0 hx1
  obtain ⟨hy, hty⟩ := diagonal_from_opposite_nulls t y ty hy0 hy1
  obtain ⟨hz, htz⟩ := diagonal_from_opposite_nulls t z tz hz0 hz1
  exact ⟨by linarith, by linarith, by linarith, htx, hty, htz,
    shear_from_mixed_null t x y tx ty xy hx hy htx hty hxy,
    shear_from_mixed_null t x z tx tz xz hx hz htx htz hxz,
    shear_from_mixed_null t y z ty tz yz hy hz hty htz hyz⟩

end OPH.NullFrameControl
