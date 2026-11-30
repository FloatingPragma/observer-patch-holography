import Mathlib.Data.Complex.Basic
import Mathlib.Tactic

namespace OPH.MamenasVisser.ReturnCirculation

abbrev TriangleRead := ℤ × ℤ × ℤ

/-- Fluxes are read on the direct edge and the two detour edges, oriented
    from the launch toward the destination. -/
def boundary (field : TriangleRead) : TriangleRead :=
  (-field.1 - field.2.1, field.2.1 - field.2.2, field.1 + field.2.2)

theorem path_boundary (q : ℤ) : boundary (q, 0, 0) = boundary (0, q, q) := by
  simp [boundary]

theorem cycle_boundary (q : ℤ) : boundary (q, -q, -q) = (0, 0, 0) := by
  simp [boundary]

/-- If the field record is unchanged and both charge readings satisfy the
    same calibrated Gauss identity, there is no compensated charge step. -/
theorem fixed_field_charge (before after base : TriangleRead) (field : TriangleRead)
    (hbefore : before = base + boundary field)
    (hafter : after = base + boundary field) : before = after :=
  hbefore.trans hafter.symm

/-- When the field or a retained copy resolves the paths, the sign outputs
    add probabilities of orthogonal components. They have equal weight. -/
theorem resolved_paths_same_sign (direct detour : ℂ) :
    (direct / 2).normSq + (detour / 2).normSq =
      (direct / 2).normSq + (-detour / 2).normSq := by
  simp

end OPH.MamenasVisser.ReturnCirculation
