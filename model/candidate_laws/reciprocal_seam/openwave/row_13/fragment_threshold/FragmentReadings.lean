import Std

namespace ReciprocalSeam.FragmentReadings

/-- Addition of any number of nonnegative weighted channels, each with a
three-pair pass rate at most one third, preserves the cap. The weights can
include the measured weak-placement frequencies. -/
theorem mixture_cap (counts : List (Nat × Nat))
    (channels : ∀ r ∈ counts, 3 * r.1 ≤ r.2) :
    3 * (counts.map Prod.fst).sum ≤ (counts.map Prod.snd).sum := by
  induction counts with
  | nil => simp
  | cons r tail ih =>
    have head := channels r (by simp)
    have rest := ih (fun x hx => channels x (by simp [hx]))
    simp only [List.map_cons, List.sum_cons]
    omega

/-- A quark-like regional charge requires at least two colour stocks in
the signed dictionary when whole lower weak units are the only other source. -/
theorem minimum_colour {c l : Int} (hc : 0 ≤ c)
    (tag : c - 3*l = -1 ∨ c - 3*l = 2) : 2 ≤ c := by omega

/-- Even the upper end of the separated neutral interval is below the
lower end of the complete neutral ground interval, in the common meter. -/
theorem neutral_threshold {pieces whole : Int} (cut : pieces ≤ 14992)
    (joined : 15418 ≤ whole) : 426 ≤ whole - pieces := by omega

/-- If every value of a finite preparation has the same named reading
after a service, composing any finite list of such services preserves it. -/
theorem preserve_reading {α β : Type} (read : α → β) (services : List (α → α))
    (quiet : ∀ f ∈ services, ∀ x, read (f x) = read x) (initial : α) :
    read (services.foldl (fun x f => f x) initial) = read initial := by
  induction services generalizing initial with
  | nil => rfl
  | cons f rest ih =>
    rw [List.foldl_cons, ih (fun g hg => quiet g (by simp [hg])), quiet f (by simp)]

/-- Smallest matched twelve-site gap in each complete list of zero-flux
fragment sectors, including local octets. Inputs are measured energy
bounds on this meter in ten-thousandths of its exchange unit. -/
theorem twelve_site_margins {neutral charged neutralCut chargedCut : Int}
    (hn : neutral ≤ 14912) (hc : charged ≤ 14389)
    (fn : 15196 ≤ neutralCut) (fc : 14772 ≤ chargedCut) :
    284 ≤ neutralCut - neutral ∧ 383 ≤ chargedCut - charged := by omega

/-- Either of the twelve-site charge-selected three-odd rates excludes
the two-fragment mixture bound. Probabilities are measured in millionths. -/
theorem charge_selected_witness {p : Nat} (observed : 476660 ≤ p) :
    1000000 < 3*p := by omega

end ReciprocalSeam.FragmentReadings
