import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
Finite consequences for one matched comparison of two banks of cut readings.
The coordinates of G are the calibrated gradient response to one raw third
at a holder, relative to a common return. Net charge includes the probe.
The linear response, the measured moments and the split into orthogonal
components are physical inputs. No identification with rest energy is made.
-/

namespace ReciprocalSeam.PairedWork

noncomputable section

variable {I D Ω : Type*} [Fintype I] [Fintype D] [Fintype Ω]

def mean (p x : Ω → ℝ) : ℝ := ∑ w, p w * x w

def cutWork (G : I → D → ℝ) (q : I → ℝ) : ℝ :=
  (∑ d, (∑ i, G i d * q i)^2) / 18

def resistance (G : I → D → ℝ) (i j : I) : ℝ :=
  ∑ d, (G i d - G j d)^2

private theorem scalar (z q : I → ℝ) (h : ∑ i, q i = 0) :
    (∑ i, ∑ j, (z i - z j)^2 * (q i * q j)) = -2 * (∑ i, z i * q i)^2 := by
  calc
    _ = (∑ i, z i^2 * q i) * (∑ j, q j) + (∑ i, q i) * (∑ j, z j^2 * q j)
          - 2 * ((∑ i, z i * q i) * (∑ j, z j * q j)) := by
      simp only [Finset.sum_mul, Finset.mul_sum, ← Finset.sum_add_distrib,
        ← Finset.sum_sub_distrib]
      refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
      ring
    _ = _ := by rw [h]; ring

variable [LinearOrder I]

/-- The order counts each unordered pair once. -/
def upper (R : I → I → ℝ) (i j : I) : ℝ := if i < j then R i j else 0

def pairWork (R x : I → I → ℝ) : ℝ :=
  -(∑ i, ∑ j, upper R i j * x i j) / 18

private theorem twice (G : I → D → ℝ) (q : I → ℝ) :
    2 * (∑ i, ∑ j, upper (resistance G) i j * (q i * q j)) =
      ∑ i, ∑ j, resistance G i j * (q i * q j) := by
  rw [two_mul]
  conv_lhs => rhs; rw [Finset.sum_comm]
  rw [← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun j _ => ?_
  have sym : resistance G j i = resistance G i j := by
    refine Finset.sum_congr rfl fun d _ => ?_
    ring
  rcases lt_trichotomy i j with h | rfl | h
  · simp [upper, h, not_lt_of_ge h.le]
  · simp [upper, resistance]
  · simp [upper, h, not_lt_of_ge h.le, sym, mul_comm (q j) (q i)]

/-- Squared gradient work in raw thirds. Neutrality removes the common return. -/
theorem pair_formula (G : I → D → ℝ) (q : I → ℝ) (h : ∑ i, q i = 0) :
    cutWork G q = pairWork (resistance G) (fun i j => q i * q j) := by
  have t := twice G q
  have e : (∑ i, ∑ j, resistance G i j * (q i * q j)) =
      -2 * (∑ d, (∑ i, G i d * q i)^2) := by
    unfold resistance
    simp only [Finset.sum_mul]
    calc
      _ = ∑ d, ∑ i, ∑ j, (G i d - G j d)^2 * (q i * q j) := by
        rw [Finset.sum_comm (s := (Finset.univ : Finset D))]
        exact Finset.sum_congr rfl fun i _ => Finset.sum_comm
      _ = _ := by
        rw [Finset.mul_sum]
        exact Finset.sum_congr rfl fun d _ => scalar (fun i => G i d) q h
  unfold cutWork pairWork
  linarith only [t, e]

def avgCharge (p : Ω → ℝ) (q : Ω → I → ℝ) (i : I) : ℝ :=
  mean p (fun w => q w i)

def productMoment (p : Ω → ℝ) (q : Ω → I → ℝ) (i j : I) : ℝ :=
  mean p (fun w => q w i * q w j)

def covariance (p : Ω → ℝ) (q : Ω → I → ℝ) (i j : I) : ℝ :=
  productMoment p q i j - avgCharge p q i * avgCharge p q j

def centered (G : I → D → ℝ) (p : Ω → ℝ) (q : Ω → I → ℝ) : ℝ :=
  mean p (fun w => cutWork G (q w)) - cutWork G (avgCharge p q)

private theorem pair_sub (R x y : I → I → ℝ) :
    pairWork R x - pairWork R y = pairWork R (fun i j => x i j - y i j) := by
  simp only [pairWork, mul_sub, Finset.sum_sub_distrib]
  ring

theorem mean_formula (G : I → D → ℝ) (p : Ω → ℝ) (q : Ω → I → ℝ)
    (h : ∀ w, ∑ i, q w i = 0) :
    mean p (fun w => cutWork G (q w)) = pairWork (resistance G) (productMoment p q) := by
  have pull (x : Ω → ℝ) : (∑ w, x w / 18) = (∑ w, x w) / 18 := by
    simp only [div_eq_mul_inv, Finset.sum_mul]
  simp only [mean, pair_formula G _ (h _), pairWork, productMoment,
    mul_div_assoc', mul_neg, pull, Finset.sum_neg_distrib, Finset.mul_sum]
  rw [Finset.sum_comm]
  congr 2
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun w _ => ?_
  ring

/-- Centering replaces every pair product by its covariance, including
the target-probe pairs. A deterministic probe has zero covariance. -/
theorem centered_formula (G : I → D → ℝ) (p : Ω → ℝ) (q : Ω → I → ℝ)
    (h : ∀ w, ∑ i, q w i = 0) :
    centered G p q = pairWork (resistance G) (covariance p q) := by
  have hq : ∑ i, avgCharge p q i = 0 := by
    unfold avgCharge mean
    rw [Finset.sum_comm]
    simp [← Finset.mul_sum, h]
  unfold centered
  rw [mean_formula G p q h, pair_formula G _ hq, pair_sub]
  rfl

inductive Group where
  | within | between | probe
  deriving DecidableEq

def value (a b c : ℝ) : Group → ℝ
  | .within => a
  | .between => b
  | .probe => c

def total (R : I → I → ℝ) (group : I → I → Group) (k : Group) : ℝ :=
  ∑ i, ∑ j, if group i j = k then upper R i j else 0

private theorem grouped (R x y : I → I → ℝ) (g : I → I → Group) (a b c : ℝ)
    (h : ∀ i j, i < j → x i j - y i j = value a b c (g i j)) :
    pairWork R x - pairWork R y =
      -(total R g .within * a + total R g .between * b + total R g .probe * c) / 18 := by
  rw [pair_sub]
  simp only [pairWork, total, Finset.sum_mul, ← Finset.sum_add_distrib]
  congr 2
  refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
  by_cases hij : i < j
  · rw [h i j hij]
    cases g i j <;> simp [value]
  · simp [upper, hij]

/-- The matched within contribution is the only surviving difference. -/
theorem centered_gap (R n p : I → I → ℝ) (g : I → I → Group)
    (hn : ∀ i j, i < j → n i j = value (-1) (-1/9) 0 (g i j))
    (hp : ∀ i j, i < j → p i j = value (-4/9) (-1/9) 0 (g i j)) :
    pairWork R n - pairWork R p = 5 * total R g .within / 162 := by
  rw [grouped R n p g (-5/9) 0 0]
  · ring
  · intro i j hij
    rw [hn i j hij, hp i j hij]
    cases g i j <;> unfold value <;> ring

/-- Raw moments retain a signed contribution from the outside probe. -/
theorem raw_gap (R n p : I → I → ℝ) (g : I → I → Group)
    (h : ∀ i j, i < j → n i j - p i j = value (-2/3) (-1/9) 1 (g i j)) :
    pairWork R n - pairWork R p =
      (2 * total R g .within / 3 + total R g .between / 9 - total R g .probe) / 18 := by
  rw [grouped R n p g _ _ _ h]
  ring

/-- Write the electric reading as gradient x plus residual y. The two
incident face readings are a and b, ordered so that the curl is a-b.
Summing over links counts each face once per corner. In raw thirds the
whole expression takes the common factor 1/108. The two mixed terms
vanish after summation by the zero-cut identity below. -/
theorem edge_split (x y a b : ℝ) :
    6*(x+y)^2 + a^2 + b^2 - 2*(x+y)*(a-b) =
    6*x^2 + 12*x*y - 2*x*(a-b) +
      6*(y-(a-b)/6)^2 + (a+b)^2/2 + (a-b)^2/3 := by
  ring

omit [LinearOrder I] in
/-- Use the incidence matrix M first with the residual electric readings,
then with the face differences. The same argument applies to their means. -/
theorem zero_cut (M : I → D → ℝ) (v : I → ℝ) (y : D → ℝ)
    (h : ∀ i, ∑ d, M i d * y d = 0) :
    (∑ d, (∑ i, M i d * v i) * y d) = 0 := by
  simp only [Finset.sum_mul]
  rw [Finset.sum_comm]
  refine Finset.sum_eq_zero fun i _ => ?_
  calc
    _ = (∑ d, M i d * y d) * v i := by
      rw [Finset.sum_mul]
      refine Finset.sum_congr rfl fun d _ => ?_
      ring
    _ = 0 := by rw [h, zero_mul]

/-- The residual coordinates are expressed in common energy units, with
any positive calibration absorbed into each coordinate before squaring.
These include the electric component orthogonal to the gradient and the
magnetic displacement. -/
def excess (p : Ω → ℝ) (Y : Ω → D → ℝ) : ℝ :=
  ∑ d, mean p (fun w => (Y w d)^2)

def meanExcess (p : Ω → ℝ) (Y : Ω → D → ℝ) : ℝ :=
  ∑ d, (mean p (fun w => Y w d))^2

private theorem square_mean (p x : Ω → ℝ) (pos : ∀ w, 0 ≤ p w)
    (norm : ∑ w, p w = 1) : (mean p x)^2 ≤ mean p (fun w => (x w)^2) := by
  have expand (w : Ω) : p w * (x w - mean p x)^2 =
      p w * (x w)^2 - 2 * (p w * x w) * mean p x + p w * (mean p x)^2 := by ring
  have e : (∑ w, p w * (x w - mean p x)^2) =
      mean p (fun w => (x w)^2) - (mean p x)^2 := by
    simp only [expand, Finset.sum_add_distrib, Finset.sum_sub_distrib,
      ← Finset.sum_mul, ← Finset.mul_sum, norm]
    unfold mean
    ring
  apply sub_nonneg.mp
  rw [← e]
  exact Finset.sum_nonneg fun w _ => mul_nonneg (pos w) (sq_nonneg _)

/-- Orthogonality is needed for both the mean work and the work of the
mean. The two additions below are those measured or proved decompositions. -/
theorem released_bounds (p : Ω → ℝ) (Y : Ω → D → ℝ) (pos : ∀ w, 0 ≤ p w)
    (norm : ∑ w, p w = 1) {raw background released releasedBackground : ℝ}
    (h : released = raw + excess p Y)
    (hb : releasedBackground = background + meanExcess p Y) :
    raw - background ≤ released - releasedBackground ∧
    released - releasedBackground ≤ raw - background + excess p Y := by
  have small : meanExcess p Y ≤ excess p Y :=
    Finset.sum_le_sum fun d _ => square_mean p (fun w => Y w d) pos norm
  have lower : 0 ≤ meanExcess p Y := Finset.sum_nonneg fun _ _ => sq_nonneg _
  constructor <;> linarith only [small, lower, h, hb]

/-- A strict margin survives if all positive-sector excess contributes to
the variance and none of the neutral excess does. The upper bound allows
the opposite allocation. -/
theorem released_gap {n p N P A eN eP : ℝ}
    (gap : n - p = 5*A/162)
    (neutral : n ≤ N ∧ N ≤ n + eN)
    (positive : p ≤ P ∧ P ≤ p + eP) :
    (5*A/162 - eP ≤ N - P ∧ N - P ≤ 5*A/162 + eN) ∧
    (eP < 5*A/162 → P < N) := by
  obtain ⟨hn, hn'⟩ := neutral
  obtain ⟨hp, hp'⟩ := positive
  constructor
  · constructor <;> linarith
  · intro h
    linarith

end

end ReciprocalSeam.PairedWork
