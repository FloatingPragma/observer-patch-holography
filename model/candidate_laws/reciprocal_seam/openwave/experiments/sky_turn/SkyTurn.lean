-- Check from the RER root:
--   (cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/experiments/sky_turn/SkyTurn.lean)
import Mathlib.Data.Fin.VecNotation
import Mathlib.Data.Complex.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Tactic

/-!
# Address words of the booked transport of one cell's stocks by a port map

The port maps are data of the recharting certificate `coupled/gauge/atomic-rechart.json` of the Reciprocal Seam
law: `turn2` and `turn6` are the maps of the vertex-turn words `[2]` and `[6]`, and `halfR`, `halfS` are the
perpendicular half-turn pair `turnR`, `turnS` of `SourceLaw.MagneticVacancy`. The script `sky_turn.py` of this
folder compares the four tables with the registered data. A booked word of the map `g` moves the stock at port `i`
to port `g i`.

The theorems state which words return every address or send it to the same port, and an overlap identity for
relabellings of the addresses: if two relabellings agree on every address, the overlap of the two relabelled
patterns is the squared norm of the pattern. The amplitude one of every booked exchange is a declaration of the
registered `swap_term`, enumerated in `sky_turn.py`. It is no statement of this file. The file holds no flux word
of the seams, no census and no reader.
-/

namespace ReciprocalSeam.SkyTurn

open scoped BigOperators

def turn2 : Fin 12 → Fin 12 := ![7,1,2,4,11,0,3,8,9,5,6,10]
def turn6 : Fin 12 → Fin 12 := ![1,9,10,2,11,5,6,8,3,4,7,0]
def halfR : Fin 12 → Fin 12 := ![1,0,3,2,6,7,4,5,11,10,9,8]
def halfS : Fin 12 → Fin 12 := ![2,3,0,1,7,6,5,4,9,8,11,10]

/-- The turn about the arrival bearing keeps the arrival port 1 and its antipode 2. A stock at the arrival port
stays there under that turn, so a reading from that port does not test the word. -/
theorem arrival_port_fixed : turn2 1 = 1 ∧ turn2 2 = 2 := by decide

/-- Five turns of 72 degrees about the arrival bearing return every address. -/
theorem five_turns : ∀ i, turn2 (turn2 (turn2 (turn2 (turn2 i)))) = i := by decide

/-- The certificate word `[2,2,6,2,2,6]` of the central element returns every address. -/
theorem central_word : ∀ i, turn6 (turn2 (turn2 (turn6 (turn2 (turn2 i))))) = i := by decide

/-- Two half-turns about one axis return every address. -/
theorem two_half_turns : ∀ i, halfR (halfR i) = i ∧ halfS (halfS i) = i := by decide

/-- The two orders of the perpendicular half-turns send every address to the same port. -/
theorem orders_agree : ∀ i, halfR (halfS i) = halfS (halfR i) := by decide

/-- Overlap identity for two relabellings that agree on every address: the overlap of the two relabelled patterns
is the squared norm of the pattern, whatever the pattern. With the declared amplitude one of the booked exchange
and equal field records in both arms, a path meter on the two arms reads bright with probability one. -/
theorem overlap_of_equal_words {ι : Type*} [Fintype ι] (f g : ι → ι) (h : ∀ i, f i = g i) (ψ : ι → ℂ) :
    ∑ i, (starRingEnd ℂ) (ψ (f i)) * ψ (g i) = ∑ i, ((Complex.normSq (ψ (g i)) : ℝ) : ℂ) := by
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [h i, Complex.normSq_eq_conj_mul_self]

/-- The same for a relabelling that returns every address, against the parked pattern. -/
theorem overlap_of_identity_word {ι : Type*} [Fintype ι] (f : ι → ι) (h : ∀ i, f i = i) (ψ : ι → ℂ) :
    ∑ i, (starRingEnd ℂ) (ψ (f i)) * ψ i = ∑ i, ((Complex.normSq (ψ i) : ℝ) : ℂ) := by
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [h i, Complex.normSq_eq_conj_mul_self]

/-- The central word on the address record of one cell: overlap equal to the squared norm. -/
theorem central_word_overlap (ψ : Fin 12 → ℂ) :
    ∑ i, (starRingEnd ℂ) (ψ (turn6 (turn2 (turn2 (turn6 (turn2 (turn2 i))))))) * ψ i
      = ∑ i, ((Complex.normSq (ψ i) : ℝ) : ℂ) :=
  overlap_of_identity_word _ central_word ψ

/-- Opposite orders of the perpendicular half-turns on the address record: overlap equal to the squared norm. -/
theorem order_overlap (ψ : Fin 12 → ℂ) :
    ∑ i, (starRingEnd ℂ) (ψ (halfR (halfS i))) * ψ (halfS (halfR i))
      = ∑ i, ((Complex.normSq (ψ (halfS (halfR i))) : ℝ) : ℂ) :=
  overlap_of_equal_words _ _ orders_agree ψ

end ReciprocalSeam.SkyTurn

#print axioms ReciprocalSeam.SkyTurn.arrival_port_fixed
#print axioms ReciprocalSeam.SkyTurn.central_word
#print axioms ReciprocalSeam.SkyTurn.orders_agree
#print axioms ReciprocalSeam.SkyTurn.central_word_overlap
#print axioms ReciprocalSeam.SkyTurn.order_overlap
