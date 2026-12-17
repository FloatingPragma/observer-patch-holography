import Window

/-! Conditional reconstruction from ten angular reports.
    A common symmetric tensor in the stated units is a hypothesis
    when these reports are interpreted as normal curvature. -/

namespace V5Common.Ray

open OPH.EinsteinBranch OPH.EinsteinBranch.Quantitative

noncomputable section

abbrev Signs := Fin 3 → ℝ

def spatial (n : V 3) : Signs := ![n 1, n 2, n 3]

def inner3 (u v : Signs) : ℝ := u 0 * v 0 + u 1 * v 1 + u 2 * v 2

def normSq (u : Signs) : ℝ := inner3 u u

def p (u : Signs) : V 3 := ![1, u 0, u 1, u 2]

def pSq (u : Signs) : ℝ := normSq u - 1

def weight (u : Signs) (n : V 3) : ℝ := n 0 + inner3 u (spatial n)

/-- Unnormalized forward angular signs, including the measured gain. -/
def boost (u : Signs) (n : V 3) : Signs :=
  fun i => u i + (1 + inner3 u (spatial n) / (1 + n 0)) * spatial n i

def outer (u : Signs) : Mat 3 := fun i j => p u i * p u j

def tensor (u : Signs) : Mat 3 := fun i j => outer u i j - pSq u * eta 3 i j

def readings (u : Signs) : Coords :=
  fun r => normSq (boost u (Window.directions r))

theorem symmetric (u : Signs) (i j : Fin 4) : tensor u i j = tensor u j i := by
  unfold tensor outer
  rw [mul_comm (p u i), eta_symm i j]

theorem signedSquare (u : Signs) : quadOf (eta 3) (p u) = pSq u := by
  simp [quadOf, bilinOf, eta, Fin.sum_univ_succ, p, pSq, normSq, inner3]
  ring

private theorem expansion (u w : Signs) (c : ℝ) :
    normSq (fun i => u i + c * w i) =
      normSq u + 2*c*inner3 u w + c^2 * normSq w := by
  unfold normSq inner3
  ring

private theorem factor (g s : ℝ) (h : 0 < g) :
    2*(1+s/(1+g))*s + (1+s/(1+g))^2*(g^2-1) = (g+s)^2-1 := by
  have ne : 1+g ≠ 0 := by positivity
  field_simp
  ring

/-- The sign identity holds for every future unit input frame. -/
theorem boost_norm (u : Signs) (n : V 3)
    (unit : quadOf (eta 3) n = -1) (future : 0 < n 0) :
    normSq (boost u n) = (weight u n)^2 + pSq u := by
  have h : normSq (spatial n) = (n 0)^2 - 1 := by
    simp [quadOf, bilinOf, eta, Fin.sum_univ_succ] at unit
    simp [normSq, inner3, spatial]
    nlinarith
  unfold boost weight pSq
  rw [expansion, h, add_assoc, factor _ _ future]
  ring

theorem normal (u : Signs) (n : V 3)
    (unit : quadOf (eta 3) n = -1) (future : 0 < n 0) :
    quadOf (tensor u) n = normSq (boost u n) := by
  have pair : quadOf (outer u) n = (weight u n)^2 := by
    simp [quadOf, bilinOf, outer, p, Fin.sum_univ_succ, weight, inner3, spatial]
    ring
  unfold tensor
  rw [quadOf_sub_smul, unit, pair, boost_norm u n unit future]
  ring

theorem test (u : Signs) (r : Fin 10) :
    quadOf (tensor u) (Window.directions r) = readings u r :=
  normal u _ (Window.usable r).1 (Window.usable r).2.1

/-- The ten data predict all components even before a geometric identification. -/
theorem decode (u : Signs) :
    matrix (Window.recover (readings u)) = tensor u := by
  have calcEq : readings u = Window.forward (coordinates (tensor u)) := by
    funext r
    rw [Window.tomography, matrix_coordinates _ (symmetric u), test]
  rw [calcEq, Window.identity, matrix_coordinates _ (symmetric u)]

/-- B denotes the normalized tensor a² δ(G+Λg) / (16/(3π)).
    ε bounds the combined discrepancy on each normal reading. -/
theorem tolerance (u : Signs) (B : Mat 3) (sym : ∀ i j, B i j = B j i)
    (ε : ℝ) (he : 0 ≤ ε)
    (agree : ∀ r, |quadOf B (Window.directions r) - readings u r| ≤ ε)
    (i j : Fin 4) :
    |B i j - tensor u i j| ≤ 41/9*ε := by
  let E : Mat 3 := fun a b => B a b - 1 * tensor u a b
  have hs : ∀ a b, E a b = E b a := by
    intro a b
    unfold E
    rw [sym a b, symmetric u a b]
  have hq : ∀ r, |quadOf E (Window.directions r)| ≤ ε := by
    intro r
    unfold E
    rw [quadOf_sub_smul, one_mul, test]
    exact agree r
  simpa only [E, one_mul] using Window.bound E hs ε he hq i j

theorem forced (u : Signs) (B : Mat 3) (sym : ∀ i j, B i j = B j i)
    (agree : ∀ r, quadOf B (Window.directions r) = readings u r) :
    B = tensor u := by
  funext i j
  have h := tolerance u B sym 0 le_rfl
    (by intro r; rw [agree r, sub_self, abs_zero]) i j
  rw [mul_zero] at h
  exact sub_eq_zero.mp (abs_nonpos_iff.mp h)

theorem null_ray (u : Signs) (light : normSq u = 1)
    (B : Mat 3) (sym : ∀ i j, B i j = B j i)
    (agree : ∀ r, quadOf B (Window.directions r) = readings u r) :
    B = outer u := by
  rw [forced u B sym agree]
  funext i j
  simp [tensor, pSq, light]

assert_no_sorry signedSquare
assert_no_sorry boost_norm
assert_no_sorry decode
assert_no_sorry tolerance
assert_no_sorry forced
assert_no_sorry null_ray
#print axioms boost_norm
#print axioms decode
#print axioms tolerance
#print axioms null_ray

end
end V5Common.Ray
