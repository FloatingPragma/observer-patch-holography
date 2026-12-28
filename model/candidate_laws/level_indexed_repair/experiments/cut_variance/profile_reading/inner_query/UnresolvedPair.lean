import Mathlib.Tactic

namespace OPH.InnerQuery

/-- Under the uniform four-setting menu, two indistinguishable settings
must receive the same estimate. This is their contribution to squared error
at one aperture. The other two settings can be predicted exactly. -/
theorem unresolved_pair_error (estimate baseline displacement : ℝ) :
    ((estimate - baseline)^2 + (estimate - (baseline + displacement))^2) / 4 =
    displacement^2 / 8 + (estimate - (baseline + displacement / 2))^2 / 2 := by ring

end OPH.InnerQuery
