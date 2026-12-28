import Std

namespace OutletEndpoint

/-- Name the two working doors relative to the unique collector. -/
inductive Door where
  | before
  | collector
  | after
deriving DecidableEq, Repr

def nextDoor : Door → Door
  | .before => .collector
  | .collector => .after
  | .after => .before

def ready (d : Door) : Nat → Door
  | 0 => d
  | n + 1 => nextDoor (ready d n)

def hit (w d : Door) : Nat := if d = w then 1 else 0

def count (w d : Door) : Nat → Nat
  | 0 => 0
  | n + 1 => count w d n + hit w (ready d n)

theorem one (d : Door) :
    hit .collector d + hit .collector (nextDoor d) =
      hit .before d + hit .collector d := by
  cases d <;> decide

/-- With an arbitrary initial hand and any number of issues, the count at
    the predecessor and the two endpoint flags determine every exit. -/
theorem exits (d : Door) (n : Nat) :
    count .collector d n + hit .collector (ready d n) =
      count .before d n + hit .collector d := by
  induction n with
  | zero => rfl
  | succ n ih =>
    have h := one (ready d n)
    simp only [count, ready]
    omega

/-- With equal holdings, those reports and the two working flows also
    determine direct funding at the covered station. -/
theorem funding (d : Door) (n admitted incoming outgoing : Nat)
    (balance : admitted + incoming = outgoing + count .collector d n) :
    admitted + incoming + hit .collector (ready d n) =
      outgoing + count .before d n + hit .collector d := by
  have h := exits d n
  omega

/-- A two-unit challenge reaches the predecessor exactly once unless
    the initial ready door is the collector. -/
theorem one_observer (d : Door) :
    count .before d 2 + hit .collector d = 1 := by
  cases d <;> decide

/-- Immediately after the opening marker, the collecting door is next.
    At the chosen stop the witness sees either zero or one extra marker
    in the closing probe. No opening replica enters this interval. -/
theorem after_marker (n : Nat) :
    count .collector .collector n =
      count .before .collector n + count .before (ready .collector n) 2 := by
  have e := exits .collector n
  have p := one_observer (ready .collector n)
  have h : hit .collector .collector = 1 := rfl
  omega

end OutletEndpoint
