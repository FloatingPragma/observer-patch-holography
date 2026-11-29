import Mathlib.Algebra.Star.Basic

namespace OPH.MamenasVisser.SectorHistory

/-- A block-preserving unitary drops out of a sector-record effect. The
    result applies to matrices by using conjugate transpose as the star. -/
theorem tagged_pullback {A : Type*} [Monoid A] [StarMul A]
    (u p e : A) (hu : star u * u = 1) (hp : star p = p) (he : e * u = u * e) :
    star (u * p) * e * (u * p) = p * e * p := by
  rw [star_mul, hp]
  calc
    p * star u * e * (u * p) = p * (star u * (e * u)) * p := by simp only [mul_assoc]
    _ = p * (star u * (u * e)) * p := by rw [he]
    _ = p * e * p := by rw [← mul_assoc (star u), hu, one_mul]

/-- An acquired word survives every compatible outcome along a finite list.
    The first incompatible outcome gives zero weight to that word. The list
    can contain the distinct endpoint operators of successive bookings. -/
theorem list_pullback {A : Type*} [MonoidWithZero A] [StarMul A]
    (w : A) (good : A → Bool) (ks : List A)
    (step : ∀ k ∈ ks, star k * w * k = if good k then w else 0) :
    star ks.prod * w * ks.prod = if ks.all good then w else 0 := by
  induction ks with
  | nil => simp
  | cons k tail ih =>
    have first := step k (by simp)
    have rest := ih (fun t ht => step t (List.mem_cons_of_mem k ht))
    rw [List.prod_cons, star_mul]
    calc
      star tail.prod * star k * w * (k * tail.prod) =
          star tail.prod * (star k * w * k) * tail.prod := by simp only [mul_assoc]
      _ = if (k :: tail).all good then w else 0 := by
        rw [first]
        cases h : good k <;> simp [h, rest]

end OPH.MamenasVisser.SectorHistory
