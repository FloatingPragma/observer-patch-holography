import Mathlib.Data.List.Basic

namespace OPH.MamenasVisser.RecordReach

/-- Keep every local observation from the booked services, including the
shared public reading. The observation is allowed to read incoming stocks. -/
def history {S E R : Type*} (apply : E → S → S) (record : E → S → R) :
    S → List E → List R
  | _, [] => []
  | s, e :: later => record e s :: history apply record (apply e s) later

/-- Agreement of the stocks needed by a reader's incident comparisons and
their material components implies agreement of the full local record tape.
Any interpretation of that tape then gives the same result. -/
theorem records_agree {S M E R : Type*}
    (localStocks : S → M) (apply : E → S → S) (record : E → S → R)
    (closed : ∀ e a b, localStocks a = localStocks b →
      localStocks (apply e a) = localStocks (apply e b))
    (localRead : ∀ e a b, localStocks a = localStocks b → record e a = record e b)
    (word : List E) (a b : S) (same : localStocks a = localStocks b) :
    history apply record a word = history apply record b word := by
  induction word generalizing a b with
  | nil => rfl
  | cons e tail ih =>
    simp only [history, List.cons.injEq]
    exact ⟨localRead e a b same, ih _ _ (closed e a b same)⟩

end OPH.MamenasVisser.RecordReach
