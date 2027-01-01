import Std

namespace RestHistory

/-- Compare two single purchases at version zero with two separated
    by the supplier's first issue. The two runs end with the same
    signed transfers. This premise excludes a terminal price on the
    separate admission dates. No rule for a two-unit batch is needed. -/
theorem two_singles {Value Price : Type}
    (buy : Value → Price → Value) (finish : Value → Value)
    (cancelFinish : ∀ {a b}, finish a = finish b → a = b)
    (distinguish : ∀ a {p q}, buy a p = buy a q → p = q)
    (empty : Value) (first later : Price)
    (matched : finish (buy (buy empty first) first) =
               finish (buy (buy empty first) later)) :
    first = later :=
  distinguish _ (cancelFinish matched)

/-- In the delayed experiment the early and late S singles trade
    places with the probes. Price an additive invoice in any common
    integer subdivision of the work unit. No additivity is imposed on
    the three resting configurations. -/
theorem rest_increments {blank single pair fixed first later terminal : Int}
    (match0 : blank + fixed + first + later = terminal)
    (match1 : single + fixed + later = terminal)
    (match2 : pair + fixed = terminal)
    (same : first = later) :
    single - blank = first ∧ pair - single = first ∧
    pair - blank = 2 * (single - blank) := by
  omega


end RestHistory
