/-! Finite dependency-cone induction for the ordinary paid service.
The local step premise is checked against the sender, receiver and collector
rules in LOCAL_HISTORY.md. Indices count logical service stages. -/

namespace OPH.LocalHistory

variable {V S : Type}

/-- An initial site's state may be used at site v after t stages. Include
the site's own preceding state among the parents whenever it is retained. -/
inductive Past (parent : Nat → V → V → Prop) : Nat → V → V → Prop
  | initial (u : V) : Past parent 0 u u
  | step {t : Nat} {u w v : V} :
      Past parent t u w → parent t w v → Past parent (t+1) u v

/-- Equality on the cone suffices for equality of the full local state,
including the observer's entire journal prefix. Openings may differ elsewhere. -/
theorem same_record (parent : Nat → V → V → Prop)
    (left right : Nat → V → S)
    (localStep : ∀ t v, (∀ w, parent t w v → left t w = right t w) →
      left (t+1) v = right (t+1) v)
    (t : Nat) (v : V)
    (opening : ∀ u, Past parent t u v → left 0 u = right 0 u) :
    left t v = right t v := by
  induction t generalizing v with
  | zero => exact opening v (.initial v)
  | succ t ih =>
    apply localStep
    intro w hw
    apply ih w
    intro u hu
    exact opening u (.step hu hw)

end OPH.LocalHistory
