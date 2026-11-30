import Mathlib

namespace OPH.MamenasVisser.FamilyResponse

/-- A shared set of k temporal profiles, each multiplying one fixed residue
across the nine source/receiver entries, spans at most k measured directions. -/
theorem profile_rank_bound {k : ℕ}
    (time : Matrix (Fin 4) (Fin k) ℝ) (residues : Matrix (Fin k) (Fin 9) ℝ) :
    (time * residues).rank ≤ k :=
  (Matrix.rank_mul_le_left time residues).trans (Matrix.rank_le_width time)

end OPH.MamenasVisser.FamilyResponse
