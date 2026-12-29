/-
Exact probabilities in units (a+b√5)/40 on the native chart.
The table includes each positive pole and its five neighbours.
-/
namespace Janus

def near : List (List Nat) :=
  [[0,1,5,7,10,11], [1,0,5,7,8,9], [2,3,4,6,10,11], [3,2,4,6,8,9],
   [4,2,3,5,9,11], [5,0,1,4,9,11], [6,2,3,7,8,10], [7,0,1,6,8,10],
   [8,1,3,6,7,9], [9,1,3,4,5,8], [10,0,2,6,7,11], [11,0,2,4,5,10]]
def opp := [3,2,1,0,7,6,5,4,11,10,9,8]
def sign (p u : Nat) := ((near[p]?).getD []).contains u
def axis (p q : Nat) := p == q || (opp[p]?).getD 12 == q
def ports := List.range 12

def cell (p q : Nat) (a b : Bool) : Int × Int :=
  ports.foldl (fun z u =>
    if sign p u == a && sign q u == b then
      if axis q u then (z.1 - 5, z.2 + 5)
      else (z.1 + 5, z.2 - 1)
    else z) (0,0)

-- P(a,b) = (1+ab p·q)/4, using equality of the signs for ab = +1.
def forecast (p q : Nat) (a b : Bool) : Int × Int :=
  if axis p q then
    if (p == q) == (a == b) then (20,0) else (0,0)
  else if sign p q == (a == b) then (10,2) else (10,-2)

set_option maxRecDepth 30000
set_option maxHeartbeats 4000000

theorem every_page :
  (ports.all fun p => ports.all fun q =>
    [false,true].all fun a => [false,true].all fun b =>
      cell p q a b == forecast p q a b) = true := by decide

-- The unchanged signed update takes either outcome into a certain repeat.
theorem repeat_reading :
  (ports.all fun q => ports.all fun u =>
    sign ((opp[q]?).getD 12) u != sign q u) = true := by decide

-- Coefficients for the full page when the preparation is an antipodal pair.
def plus (a b : Int × Int) := (a.1 + b.1, a.2 + b.2)
theorem mixture :
  (ports.all fun p => ports.all fun q =>
    [false,true].all fun a => [false,true].all fun b =>
      plus (forecast p q a b) (forecast ((opp[p]?).getD 12) q a b) == (20,0)) = true :=
  by decide

-- True represents a positive sign. Equality is multiplication in {+1,-1}.
-- With the pole fixed, repeat_reading above makes the incoming report
-- equal to (previous == base). The direct factor is (base == y).
theorem direct_step (previous base y : Bool) :
    let x := previous == base
    let w := x == y
    let c := base == y
    w = (previous == c) ∧ (w == y) = x ∧ (previous == w) = c := by
  cases previous <;> cases base <;> cases y <;> decide

#print axioms direct_step
#print axioms every_page
#print axioms repeat_reading
#print axioms mixture
end Janus
