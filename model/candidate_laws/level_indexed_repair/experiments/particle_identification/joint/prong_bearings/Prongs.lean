import Mathlib.Tactic

namespace OPH.ProngBearings

/-- Normalized squared transverse momentum as a function of the selected
longitudinal momentum fraction. -/
def V (H F t : ℝ) : ℝ := H * t - F * t ^ 2

/-- Isolated elastic scattering in the rest frame of the target, in units
with c = 1. The target takes longitudinal fraction t of incident momentum p
and transverse component pY. Its energy gain K is the projectile's loss. -/
theorem elastic_mass_shell_curve {E M p μ K t Y : ℝ}
    (hE : 0 < E) (hM : 0 < M) (hp : 0 < p)
    (incoming : E ^ 2 = p ^ 2 + μ ^ 2)
    (target : (M + K) ^ 2 = M ^ 2 + p ^ 2 * (t ^ 2 + Y ^ 2))
    (projectile : (E - K) ^ 2 = μ ^ 2 + p ^ 2 * ((1 - t) ^ 2 + Y ^ 2)) :
    K = p ^ 2 * t / (E + M) ∧
    Y ^ 2 = (2 * M / (E + M)) * t - (1 - p ^ 2 / (E + M) ^ 2) * t ^ 2 := by
  have total := (add_pos hE hM).ne'
  have gain : K = p ^ 2 * t / (E + M) := by
    apply (eq_div_iff total).mpr
    linear_combination (incoming + target - projectile) / 2
  refine ⟨gain, ?_⟩
  calc
    Y ^ 2 = (2 * M * K + K ^ 2 - p ^ 2 * t ^ 2) / p ^ 2 := by
      apply (eq_div_iff (pow_ne_zero _ hp.ne')).mpr
      linear_combination -target
    _ = _ := by
      rw [gain]
      field_simp [total, hp.ne']
      ring

private theorem two_direct {H F h f x y : ℝ} (px : 0 < x) (py : 0 < y)
    (distinct : x ≠ y) (ex : V H F x = V h f x) (ey : V H F y = V h f y) :
    H = h ∧ F = f := by
  unfold V at ex ey
  have sx : H - h = (F - f) * x := by
    apply mul_left_cancel₀ px.ne'
    linear_combination ex
  have sy : H - h = (F - f) * y := by
    apply mul_left_cancel₀ py.ne'
    linear_combination ey
  have product : (x - y) * (F - f) = 0 := by linear_combination sy - sx
  have same := sub_eq_zero.mp ((mul_eq_zero.mp product).resolve_left (sub_ne_zero.mpr distinct))
  exact ⟨sub_eq_zero.mp (by simpa [same] using sx), same⟩

private theorem flipped_secant {H F h f x y : ℝ} (distinct : x ≠ y)
    (ex : V H F x = V h f (1 - x)) (ey : V H F y = V h f (1 - y)) :
    H + h - 2 * f = (F - f) * (x + y) := by
  unfold V at ex ey
  apply mul_left_cancel₀ (sub_ne_zero.mpr distinct)
  linear_combination ex - ey

private theorem three_flipped {H F h f x y z : ℝ}
    (xy : x ≠ y) (xz : x ≠ z) (yz : y ≠ z) (ex : V H F x = V h f (1 - x))
    (ey : V H F y = V h f (1 - y)) (ez : V H F z = V h f (1 - z)) :
    H = h ∧ F = f := by
  have sxy := flipped_secant xy ex ey
  have sxz := flipped_secant xz ex ez
  have product : (y - z) * (F - f) = 0 := by linear_combination sxz - sxy
  have same := sub_eq_zero.mp ((mul_eq_zero.mp product).resolve_left (sub_ne_zero.mpr yz))
  subst F
  have slope : H + h - 2 * f = 0 := by simpa using sxy
  unfold V at ex
  have intercept : f - h = 0 := by linear_combination ex - x * slope
  exact ⟨by linarith only [slope, intercept], rfl⟩

/-- The arm assignment may be reversed independently at each of four distinct
positive fractions. Either two assignments agree directly or three are reversed. -/
theorem four_unlabelled {H F h f a b c d : ℝ}
    (pa : 0 < a) (pb : 0 < b) (pc : 0 < c) (pd : 0 < d)
    (ab : a ≠ b) (ac : a ≠ c) (ad : a ≠ d) (bc : b ≠ c) (bd : b ≠ d) (cd : c ≠ d)
    (ea : V H F a = V h f a ∨ V H F a = V h f (1 - a))
    (eb : V H F b = V h f b ∨ V H F b = V h f (1 - b))
    (ec : V H F c = V h f c ∨ V H F c = V h f (1 - c))
    (ed : V H F d = V h f d ∨ V H F d = V h f (1 - d)) :
    H = h ∧ F = f := by
  rcases ea with ea | ea <;> rcases eb with eb | eb <;>
    rcases ec with ec | ec <;> rcases ed with ed | ed
  all_goals first
    | exact two_direct pa pb ab ea eb
    | exact two_direct pa pc ac ea ec
    | exact two_direct pa pd ad ea ed
    | exact two_direct pb pc bc eb ec
    | exact two_direct pb pd bd eb ed
    | exact two_direct pc pd cd ec ed
    | exact three_flipped ab ac bc ea eb ec
    | exact three_flipped ab ad bd ea eb ed
    | exact three_flipped ac ad cd ea ec ed
    | exact three_flipped bc bd cd eb ec ed

/-- A nonnegative squared sum of three unit vectors gives the premise. -/
theorem one_bearing {x y z : ℝ} (total : -(3 : ℝ) / 2 ≤ x + y + z) :
    -(1 : ℝ) / 2 ≤ x ∨ -(1 : ℝ) / 2 ≤ y ∨ -(1 : ℝ) / 2 ≤ z := by
  by_contra! neg
  obtain ⟨hx, hy, hz⟩ := neg
  linarith only [hx, hy, hz, total]

/-- At the selected bearing the squared net impulse is at least a quarter
of the squared sum of the two individual impulse magnitudes. -/
theorem squared_impulse_floor {a s d : ℝ} (ha : 0 < a) (hs : 0 < s)
    (hd : -(1 : ℝ) / 2 ≤ d) : (a + s) ^ 2 / 4 ≤ a ^ 2 + s ^ 2 + 2 * a * s * d := by
  have nonneg : 0 ≤ a * s * (2 * d + 1) :=
    mul_nonneg (mul_nonneg ha.le hs.le) (by linarith only [hd])
  nlinarith only [nonneg, sq_nonneg (a - s)]

end OPH.ProngBearings
