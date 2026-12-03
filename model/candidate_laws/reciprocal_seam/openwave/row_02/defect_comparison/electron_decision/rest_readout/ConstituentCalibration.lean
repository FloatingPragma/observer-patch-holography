import Mathlib

/-! Finite observer comparisons for the homogeneous weak-upper exchange apparatus.
The seven-stock calibration result is restricted to additive local work ledgers.
The source.py input audit checks the inventory conservation on every nonzero
registered material-write outcome. No continuum clock identification is assumed. -/

namespace ReciprocalSeam.ConstituentCalibration

/-- Half the signed difference across each incident seam of an undirected
exchange chart. The all-upper comparator has zero exchange on every seam. -/
noncomputable def halfLaplacian {V : Type*} (neighbors : V → List V) (f : V → ℂ) (p : V) : ℂ :=
  ((neighbors p).map (fun q => (f p - f q) / 2)).sum

theorem uniform_exchange_zero {V : Type*} (neighbors : V → List V)
    (amplitude : ℂ) (p : V) :
    halfLaplacian neighbors (fun _ => amplitude) p = 0 := by
  simp [halfLaplacian]

/-- A bias that acts only on the lower component remains visible in the
uniform-line reading against all upper. -/
theorem uniform_line_bias {V : Type*} (neighbors : V → List V) (z bias : ℂ) (p : V) :
    halfLaplacian neighbors (fun _ => z) p + bias*z = bias*z := by
  rw [uniform_exchange_zero, zero_add]

inductive Stock where
  | vacant | colourR | colourG | colourB | upper | lower | double
  deriving DecidableEq

open Stock

def weakCount : Stock → ℚ
  | upper | lower => 1 | double => 2 | _ => 0

def colourCount : Stock → ℚ
  | colourR | colourG | colourB => 1 | _ => 0

def offset (w c : ℚ) (s : Stock) : ℚ := w*weakCount s + c*colourCount s

/-- Any outcome that conserves both inventories is insensitive to either
offset in the total pre/post work. Holds for arbitrary additive site energy. -/
theorem work_preserved (E : Stock → ℚ) (w c : ℚ) (a b d e : Stock)
    (hw : weakCount a + weakCount b = weakCount d + weakCount e)
    (hc : colourCount a + colourCount b = colourCount d + colourCount e) :
    (E a + offset w c a) + (E b + offset w c b) -
      (E d + offset w c d) - (E e + offset w c e) =
      E a + E b - E d - E e := by
  unfold offset
  linear_combination w*hw + c*hc

/-- Zero differences between two ledgers in the inherited vacuum convention,
all intra-block splittings, and the double/vacancy to upper/lower transition. -/
def invisible (d : Stock → ℚ) : Prop :=
  d vacant = 0 ∧ d colourR = d colourG ∧ d colourG = d colourB ∧
  d upper = d lower ∧ d double + d vacant = d upper + d lower

theorem complete_nullspace (d : Stock → ℚ) :
    invisible d ↔ ∃ w c : ℚ, ∀ s, d s = offset w c s := by
  constructor
  · rintro ⟨hv, hrg, hgb, hul, hd⟩
    refine ⟨d upper, d colourR, ?_⟩
    intro s
    cases s <;> simp [offset, weakCount, colourCount] <;> linarith
  · rintro ⟨w, c, h⟩
    simp [invisible, h, offset, weakCount, colourCount]
    ring

/-- Without a cross-sector calibration, any desired change to the lower
stock's energy can occur with exactly the same listed work records. -/
theorem arbitrary_lower_difference (k : ℚ) :
    ∃ d, invisible d ∧ d lower - d vacant = k := by
  refine ⟨offset k 0, (complete_nullspace _).mpr ⟨k, 0, fun _ => rfl⟩, ?_⟩
  simp [offset, weakCount, colourCount]

/-- One neutral-upper/vacancy comparison fixes both weak single-stock
energies and the double stock; a colour-only ambiguity can remain. -/
theorem one_neutral_calibration_suffices (d : Stock → ℚ) (old : invisible d)
    (neutral : d upper - d vacant = 0) :
    d lower = 0 ∧ d upper = 0 ∧ d double = 0 ∧
      ∃ c : ℚ, ∀ s, d s = offset 0 c s := by
  obtain ⟨w,c,h⟩ := (complete_nullspace d).mp old
  have hw : w = 0 := by simpa [h, offset, weakCount, colourCount] using neutral
  subst w
  exact ⟨by simp [h, offset, weakCount, colourCount], by simp [h, offset, weakCount, colourCount],
    by simp [h, offset, weakCount, colourCount], c, h⟩

end ReciprocalSeam.ConstituentCalibration
