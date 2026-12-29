import Mathlib

namespace AnnularAperture

/-- A common reading cannot approximate two slopes separated by h with uniform
error smaller than h/2. The experimental premise is equality of the complete
conditional channel, and the two historical slopes are measured separately. -/
theorem common_reading_error {prediction h error : ℝ}
    (low : |prediction| ≤ error) (high : |h - prediction| ≤ error) :
    h / 2 ≤ error := by
  linarith [le_abs_self prediction, le_abs_self (h - prediction)]

/-- For the difference between the two affected slopes the targets are opposite. -/
theorem common_contrast_error {prediction h error : ℝ}
    (low : |prediction + h| ≤ error) (high : |h - prediction| ≤ error) :
    h ≤ error := by
  linarith [le_abs_self (prediction + h), le_abs_self (h - prediction)]

end AnnularAperture
