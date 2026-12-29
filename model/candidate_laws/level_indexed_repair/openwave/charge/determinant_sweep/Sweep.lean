import Mathlib.Data.Complex.Basic
import Mathlib.Tactic

/-! Algebra for a determinant-phase comparison. The native references do not
supply the compared representations, a coherent transfer or a lifted sweep. -/
namespace OPH.Charge.DeterminantSweep

/-- The left mode is the second coordinate of a unitary two-dimensional
response. Sending the right mode through a nonzero transfer before or after
the command gives the same amplitude, hence column two is (0,t), where t
is the right-hand phase. Qualification of the right partner as determinant
gives det A = t. Orthogonality is the indicated column inner product. -/
theorem determinant_bridge (a b c d t : ℂ) (ht : t ≠ 0)
    (hb : b = 0) (hd : d = t) (hdet : a*d-b*c = t)
    (hortho : star a*b+star c*d = 0) : a = 1 ∧ c = 0 := by
  subst b
  subst d
  simp at hdet hortho
  constructor
  · apply mul_right_cancel₀ ht
    simpa using hdet
  · exact hortho.resolve_right ht

/-- A closed carry with determinant winding w kills the deck character
r*w mod 6 of each honest representation. An odd winding forces even r. -/
theorem odd_sweep : ∀ w r : Fin 6,
    w.val % 2 = 1 → (w.val*r.val) % 6 = 0 → r.val % 2 = 0 := by decide

/-- A winding nonzero mod 3 may be supplied by a second sweep. Together
with an odd winding it suffices to force the whole deck kernel. -/
theorem two_sweeps : ∀ u v r : Fin 6,
    u.val % 2 = 1 → v.val % 3 ≠ 0 →
    (u.val*r.val) % 6 = 0 → (v.val*r.val) % 6 = 0 → r.val = 0 := by decide

/-- r ≡ 2t + 3n + y (mod 6), using n = twice the weak weight.
All matter on the physical quotient satisfies each genuine sweep relation.
3n+y is six times electric charge in the electron comparison. -/
theorem no_half (t n y r : ℤ) (deck : r % 6 = (2*t+3*n+y) % 6)
    (even : r % 2 = 0) (k : ℤ) : 3*n+y ≠ 3*(2*k+1) := by omega

theorem singlet_integer (n y r : ℤ) (deck : r % 6 = (3*n+y) % 6)
    (trivial : r % 6 = 0) : 6 ∣ 3*n+y := by omega

/-- On a cover that lacks the weak/hypercharge parity relation, the
two one-dimensional weak- and colour-singlet representations of weight
-3 tensor to the right electron, *for every* operation. -/
theorem split_intertwines (z : ℂˣ) : z^(-3 : ℤ) * z^(-3 : ℤ) = z^(-6 : ℤ) := by
  rw [← zpow_add]
  norm_num

/-- Their individual responses to the order-two deck element are visible.
Their joint response and that of the one-electron right mode are invisible. -/
theorem split_deck : (-1 : ℂ)^(-3 : ℤ) = -1 ∧ (-1 : ℂ)^(-6 : ℤ) = 1 := by norm_num

/-- A sharp odd half is separated by at least 1/(2m) from an odd
denominator grid (m=3 for thirds, m=1 for integers). An independently
bounded perturbation may therefore suffice at finite precision. -/
theorem odd_grid_gap (j k m b : ℤ) (hodd : m = 2*b+1) (hm : 0 < m) :
    (1 : ℝ) / (2*m) ≤ |(2*k+1 : ℝ)/2 - (j : ℝ)/m| := by
  have hi : 2*j ≠ (2*k+1)*m := by
    rw [hodd]
    intro h
    have eq : (2*k+1)*(2*b+1) = 2*(2*k*b+k+b)+1 := by ring
    omega
  have disj : 1 ≤ (2*k+1)*m-2*j ∨ 1 ≤ 2*j-(2*k+1)*m := by omega
  have pos : (0 : ℝ) < m := by exact_mod_cast hm
  rw [le_abs]
  rcases disj with h | h
  · left
    have h' : (1 : ℝ) ≤ (2*(k:ℝ)+1)*m-2*j := by exact_mod_cast h
    field_simp [ne_of_gt pos]
    nlinarith
  · right
    have h' : (1 : ℝ) ≤ 2*(j:ℝ)-(2*k+1)*m := by exact_mod_cast h
    field_simp [ne_of_gt pos]
    nlinarith

/-- Less than 1/12 turn endpoint uncertainty and a half-turn increment
bound remove every integer alias of a nominal one-third advance. -/
theorem third_step (a b : ℝ) (k : ℤ)
    (ha : -(1/12 : ℝ) < a ∧ a < 1/12)
    (hb : -(1/12 : ℝ) < b ∧ b < 1/12)
    (step : -(1/2 : ℝ) < 1/3+b-a+k ∧ 1/3+b-a+k < 1/2) : k = 0 := by
  by_contra h
  have hs : k ≤ -1 ∨ 1 ≤ k := by omega
  rcases hs with neg | pos
  · have hn : (k : ℝ) ≤ -1 := by exact_mod_cast neg
    linarith [ha.1, hb.2, step.1]
  · have hp : (1 : ℝ) ≤ k := by exact_mod_cast pos
    linarith [ha.2, hb.1, step.2]

end OPH.Charge.DeterminantSweep
