import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace ReciprocalSeam.ChamberLoading

/-- Three mean work readings in a stationary dock. The first two compare
the full and parked contact settings of the occupied source and bank.
The last delivers the stock between open chambers with zero field work. -/
def readings (srcOn srcOff bankOn bankOff : ℝ) : ℝ × ℝ × ℝ :=
  (srcOn - srcOff, bankOn - bankOff, srcOn - bankOn)

/-- The three readings fix all four charged-above-vacant energies up to
exactly one common translation. Each entry is already blank subtracted. -/
theorem same_readings_iff_translation (s u r v s' u' r' v' : ℝ) :
    readings s u r v = readings s' u' r' v' ↔
      ∃ k : ℝ, s' = s + k ∧ u' = u + k ∧ r' = r + k ∧ v' = v + k := by
  constructor
  · intro h
    have a := congrArg Prod.fst h
    have b := congrArg (fun x : ℝ × ℝ × ℝ => x.2.1) h
    have c := congrArg (fun x : ℝ × ℝ × ℝ => x.2.2) h
    simp [readings] at a b c
    exact ⟨s' - s, by ring, by linarith, by linarith, by linarith⟩
  · rintro ⟨k, rfl, rfl, rfl, rfl⟩
    simp [readings]

/-- If a separate observer measures the occupied bank's parked excess,
the very same three readings give the open source excess with no fit. -/
theorem source_from_parked_bank (s u r v : ℝ) :
    s = (readings s u r v).2.2 + (readings s u r v).2.1 + v := by
  simp [readings]

/-- An on/off comparison at fixed stock cannot sense a common phase on
both switching branches, including when the guide-off branch is occupied. -/
theorem controlled_overlap_same (off on z : ℂ) (hz : star z * z = 1) :
    star (z * off) * (z * on) = star off * on := by
  simp only [star_mul]
  calc
    star off * star z * (z * on) = star off * (star z * z) * on := by ring
    _ = star off * on := by rw [hz]; ring

/-- The absorber measures a site difference. A stock moved out of a filled
reference costs one particle addition plus one hole removal. Adding these
two readings to the three loading readings leaves the parked energy free.
The bank's clock words can be carried unchanged when its implemented
update does not depend on the common energy assignment. -/
theorem parked_energy_any_value {Clock : Type} (clock : Clock)
    (s u r v hole candidate : ℝ) :
    ∃ s' u' r' hole' : ℝ,
      (readings s' u' r' candidate, u' - candidate, candidate + hole', clock) =
      (readings s u r v, u - v, v + hole, clock) := by
  let k := candidate - v
  refine ⟨s + k, u + k, r + k, hole - k, ?_⟩
  have unchanged := (same_readings_iff_translation s u r v (s + k) (u + k) (r + k) candidate).2
    ⟨k, rfl, rfl, rfl, by dsimp [k]; ring⟩
  have sites : u + k - candidate = u - v := by dsimp [k]; ring
  have pair : candidate + (hole - k) = v + hole := by dsimp [k]; ring
  rw [← unchanged, sites, pair]

/-- Conjugation would allocate a measured particle-hole threshold
equally if independently established on the same physical reference. -/
theorem addition_from_equal_removal (add remove threshold : ℝ)
    (hsum : add + remove = threshold) (hsymm : add = remove) :
    add = threshold / 2 := by linarith

/-- A second possible inference at zero threshold requires separate
nonnegative addition and removal costs on the claimed vacuum. -/
theorem zero_pair_on_passive_reference (add remove : ℝ)
    (hsum : add + remove = 0) (hp : 0 ≤ add) (hh : 0 ≤ remove) :
    add = 0 ∧ remove = 0 := by constructor <;> linarith

end ReciprocalSeam.ChamberLoading
