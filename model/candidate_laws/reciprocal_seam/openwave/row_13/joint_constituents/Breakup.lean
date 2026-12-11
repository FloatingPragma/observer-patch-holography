import Std

namespace ReciprocalSeam.ConstituentBreakup

/-- Electric work in eighteenth units, with one signed electrode per seam. -/
def work (readings : List Int) : Int := (readings.map (fun f => f*f)).sum

/-- Opening one vacant place duplicates the electric reading at that cut of
an ordered, balanced line. All other readings translate or stay fixed. -/
theorem gapWork (left right : List Int) (f : Int) :
    work (left ++ [f] ++ right) - work (left ++ right) = f*f := by
  simp [work, List.sum_append] <;> omega

/-- After the first region of charge -q, the two equal stocks in the middle
region give the successive cut fluxes -q, 0, and q. -/
theorem threeGaps (left right : List Int) (q : Int) :
    work (left ++ [-q] ++ right) - work (left ++ right) = q*q ∧
    work (left ++ [-q+q] ++ right) - work (left ++ right) = 0 ∧
    work (left ++ [-q+q+q] ++ right) - work (left ++ right) = q*q := by
  have zeroCut : -q + q = 0 := by omega
  simp only [gapWork, zeroCut, Int.neg_mul_neg, Int.zero_mul, Int.zero_add, and_self]

end ReciprocalSeam.ConstituentBreakup
