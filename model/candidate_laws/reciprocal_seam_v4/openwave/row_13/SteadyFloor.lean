import Init

/-!
Scalar part of the four-line comparison in steady_floor.md. The spectral
resolution, the calibration of each line, and the Cauchy bound converting
the measured determinant projections to weight caps are hypotheses.
No eigenvector calculation or claim about other breakup channels is proved
here. Prices and probabilities are scaled by 10^9 each, weighted prices
by 10^18. The ordered-ring variables need not be integers.
-/

namespace ReciprocalSeam.SteadyFloor

open Std Lean.Grind

variable {R : Type} [CommRing R] [LE R] [LT R] [LawfulOrderLT R]
  [IsLinearOrder R] [OrderedRing R]

/-- The eight measured prices less 100000 in billionths per sweep. -/
def floorPrice (i : Fin 8) : R :=
  match i.val with
  | 0 => 3005955755
  | 1 => 3068061192
  | 2 => 3852374153
  | 3 => 3904594652
  | 4 => 4115536827
  | 5 => 4163257451
  | 6 => 4223597962
  | _ => 4435126234

/-- The eight determinant overlaps plus 5000 in billionths at every offset. -/
def cap (i : Fin 8) : R :=
  match i.val with
  | 0 => 13065419
  | 1 => 22090866
  | 2 => 22619097
  | 3 => 25823211
  | 4 => 27860500
  | 5 => 45228342
  | 6 => 23310625
  | _ => 38103679

def eight (x : Fin 8 → R) : R :=
  x 0 + x 1 + x 2 + x 3 + x 4 + x 5 + x 6 + x 7

private theorem contribution {p f a b : R} (hp : 0 ≤ p) (lo : a ≤ f)
    (hi : p ≤ b) (ok : a ≤ 4550000000) :
    4550000000 * p - f * p ≤ (4550000000 - a) * b := by
  have h1 := OrderedRing.mul_le_mul_of_nonneg_right lo hp
  have h2 := OrderedRing.mul_le_mul_of_nonneg_left hi (c := 4550000000 - a) (by grind)
  grind

/-- p and f are spectral weights and prices on the first eight lines.
The complement has total weight w and contributes h to the joined mean.
The same argument covers mixtures because the caps are linear inequalities. -/
theorem split_floor {p f : Fin 8 → R} {w h : R}
    (prob : ∀ i, 0 ≤ p i) (lo : ∀ i, floorPrice i ≤ f i)
    (hit : ∀ i, p i ≤ cap i)
    (total : eight p + w = 1000000000)
    (high : 4550000000 * w ≤ h) :
    4423061164056146908 ≤ eight (fun i => f i * p i) + h := by
  have one (i : Fin 8) (ok : floorPrice (R := R) i ≤ 4550000000) :=
    contribution (prob i) (lo i) (hit i) ok
  have a := one 0 (by simp [floorPrice]; grind)
  have b := one 1 (by simp [floorPrice]; grind)
  have c := one 2 (by simp [floorPrice]; grind)
  have d := one 3 (by simp [floorPrice]; grind)
  have e := one 4 (by simp [floorPrice]; grind)
  have k := one 5 (by simp [floorPrice]; grind)
  have l := one 6 (by simp [floorPrice]; grind)
  have m := one 7 (by simp [floorPrice]; grind)
  simp [floorPrice, cap] at a b c d e k l m
  unfold eight at total ⊢
  grind

/-- Conversely a complete determinant preparation has less than .084
probability of a reading in the four lowest lines. -/
theorem low_weight {p : Fin 8 → R} (hit : ∀ i, p i ≤ cap i) :
    p 0 + p 1 + p 2 + p 3 < 84000000 := by
  have a := hit 0
  have b := hit 1
  have c := hit 2
  have d := hit 3
  simp [cap] at a b c d
  grind

/-- A complete split cannot occur at a stop where the conserved joined
mean is still at most 3.905, in particular after free motion from the
four low lines. A nonzero probability of a split flag is allowed. -/
theorem conserved_exclusion {p f : Fin 8 → R} {w h initial : R}
    (prob : ∀ i, 0 ≤ p i) (lo : ∀ i, floorPrice i ≤ f i)
    (hit : ∀ i, p i ≤ cap i)
    (total : eight p + w = 1000000000)
    (high : 4550000000 * w ≤ h)
    (low : initial ≤ 3905000000000000000)
    (conserved : eight (fun i => f i * p i) + h = initial) : False := by
  have lower := split_floor prob lo hit total high
  grind

/-- Integer-scaled separating functional for the six cosine columns. -/
def dual (x : Fin 6 → R) : R :=
  9871 * x 0 + 114 * x 1 + 3975 * x 2 - 2787 * x 3 - 938 * x 4 - 10000 * x 5

private theorem average {w : Int → R} {row : Int → Fin 6 → R}
    (nonneg : ∀ t, 0 ≤ w t)
    (positive : ∀ t, -14 ≤ t → t ≤ 14 → (234 : R) ≤ dual (row t))
    (ts : List Int) (support : ∀ t ∈ ts, -14 ≤ t ∧ t ≤ 14) :
    234 * (ts.map w).sum ≤ dual (fun i => (ts.map (fun t => w t * row t i)).sum) := by
  induction ts with
  | nil => simp [dual]; grind
  | cons t ts ih =>
    have span := support t (by simp)
    have one := OrderedRing.mul_le_mul_of_nonneg_left (positive t span.1 span.2) (nonneg t)
    have tail := ih (fun j hj => support j (by simp [hj]))
    simp only [dual, List.map_cons, List.sum_cons] at one tail ⊢
    grind

/-- After shifting the supported delays, the positive dual certificate
from test_steady_floor.py rules out cancelling all six cosine moments.
The six phase differences and their cosine bounds are external inputs. -/
theorem span_28_impossible {w : Int → R} {row : Int → Fin 6 → R}
    (nonneg : ∀ t, 0 ≤ w t)
    (positive : ∀ t, -14 ≤ t → t ≤ 14 → (234 : R) ≤ dual (row t))
    (ts : List Int) (support : ∀ t ∈ ts, -14 ≤ t ∧ t ≤ 14)
    (total : (ts.map w).sum = 1)
    (cancel : ∀ i, (ts.map (fun t => w t * row t i)).sum = 0) : False := by
  have bound := average nonneg positive ts support
  simp only [dual, total, cancel] at bound
  grind

end ReciprocalSeam.SteadyFloor
