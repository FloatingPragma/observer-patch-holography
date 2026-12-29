import Mathlib.Tactic

namespace ObserverInertia

/-- Strict Cauchy inequality for the two vectors (√a,x) and (√a,y).
The positive common first coordinate prevents proportionality when x ≠ y. -/
private theorem product_gt (a x y u v : ℝ) (ha : 0 < a) (different : x ≠ y)
    (hu : 0 ≤ u) (hv : 0 ≤ v) (u_sq : u ^ 2 = a + x ^ 2)
    (v_sq : v ^ 2 = a + y ^ 2) : a + x * y < u * v := by
  have determinant : (u * v) ^ 2 - (a + x * y) ^ 2 = a * (x - y) ^ 2 := by
    rw [mul_pow, u_sq, v_sq]
    ring
  have strict := mul_pos ha (sq_pos_of_ne_zero (sub_ne_zero.mpr different))
  by_contra! h
  have nonneg := mul_nonneg hu hv
  have comparison := mul_nonneg (sub_nonneg.mpr h) (add_nonneg (nonneg.trans h) nonneg)
  nlinarith only [determinant, strict, comparison]

/-- A fixed positive rest energy, a constant transverse momentum component,
and two equal nonzero additive kicks along one axis give strictly positive
second difference on the relativistic energy shell. Longitudinal momenta
are measured in energy units (c times physical momentum), and transverseSq
is the corresponding squared transverse norm. A common meter offset and
any fixed additive work cost per kick cancel. No initial rest is assumed. -/
theorem work_second_difference_pos (M transverseSq x kick E0 E1 E2 offset fee : ℝ)
    (massive : 0 < M) (transverse : 0 ≤ transverseSq) (push : kick ≠ 0)
    (e0 : 0 ≤ E0) (e1 : 0 ≤ E1) (e2 : 0 ≤ E2)
    (shell0 : E0 ^ 2 = M ^ 2 + transverseSq + x ^ 2)
    (shell1 : E1 ^ 2 = M ^ 2 + transverseSq + (x + kick) ^ 2)
    (shell2 : E2 ^ 2 = M ^ 2 + transverseSq + (x + 2 * kick) ^ 2) :
    0 < (E2 + offset + 2 * fee) - 2 * (E1 + offset + fee) + (E0 + offset) := by
  have hA : 0 < M ^ 2 + transverseSq := add_pos_of_pos_of_nonneg (sq_pos_of_pos massive) transverse
  have distinct : x ≠ x + 2 * kick := by
    intro same
    apply push
    linarith
  have hprod := product_gt _ _ _ _ _ hA distinct e0 e2 shell0 shell2
  have squares : (2 * E1) ^ 2 < (E0 + E2) ^ 2 := by
    nlinarith only [shell0, shell1, shell2, hprod]
  have midpoint : 2 * E1 < E0 + E2 := by
    by_contra! h
    have factor := mul_nonneg (sub_nonneg.mpr h)
      (show 0 ≤ 2 * E1 + (E0 + E2) by positivity)
    nlinarith only [squares, factor]
  linarith

end ObserverInertia
