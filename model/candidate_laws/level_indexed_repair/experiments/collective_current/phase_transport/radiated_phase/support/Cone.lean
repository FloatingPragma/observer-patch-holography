namespace PaidClockCone

variable {Home State Reading : Type}

/-- `link` includes the register itself and every possible local payer. -/
def cone (link : Home → Home → Prop) : Nat → Home → Home → Prop
  | 0, x, y => x = y
  | n + 1, x, y => ∃ z, link x z ∧ cone link n z y

/-- Two runs may differ arbitrarily outside the finite initial neighbourhood. -/
theorem agreeAfter (link : Home → Home → Prop)
    (a b : Nat → Home → State)
    (localStep : ∀ t x, (∀ z, link x z → a t z = b t z) →
      a (t + 1) x = b (t + 1) x) (n : Nat) (x : Home)
    (initial : ∀ y, cone link n x y → a 0 y = b 0 y) :
    a n x = b n x := by
  induction n generalizing x with
  | zero => exact initial x rfl
  | succ n ih =>
    apply localStep n x
    intro z hz
    exact ih z (fun y hy => initial y ⟨z, hz, hy⟩)

/-- A sender's next issue and its preceding book use only its current
    local state, saving the final link in the support radius. -/
theorem closingIssue (link : Home → Home → Prop)
    (a b : Nat → Home → State)
    (localStep : ∀ t x, (∀ z, link x z → a t z = b t z) →
      a (t + 1) x = b (t + 1) x) (n : Nat) (x : Home)
    (initial : ∀ y, cone link n x y → a 0 y = b 0 y)
    (nextIssue : State → Reading) :
    nextIssue (a n x) = nextIssue (b n x) :=
  congrArg nextIssue (agreeAfter link a b localStep n x initial)

end PaidClockCone
