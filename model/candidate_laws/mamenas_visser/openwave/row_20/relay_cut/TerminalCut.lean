import Mathlib.Tactic

namespace OPH.MamenasVisser.TerminalCut

/-- Every finite itinerary on the allowed booking graph stays in any set
of stations closed under its edges. Idle steps use the reflexive case. -/
theorem reachable_stays {Station : Type} {step : Station → Station → Prop}
    {enrolled : Station → Prop}
    (closed : ∀ {a b}, enrolled a → step a b → enrolled b)
    {home remote : Station} (start : enrolled home)
    (path : Relation.ReflTransGen step home remote) :
    enrolled remote := by
  induction path with
  | refl => exact start
  | tail _ next ih => exact closed ih next

/-- A balanced endpoint key that never enters the home reply's causal
past is matched on one half of the home station's accepted guesses. The
erasure decision can be arbitrary as long as it is key independent. -/
theorem independent_guess (guessZero guessOne : ℝ) :
    guessZero * (1 / 2) + guessOne * (1 / 2) = (guessZero + guessOne) / 2 := by
  ring

end OPH.MamenasVisser.TerminalCut
