import Std

/-! Additive central phases on paths, the local price variation and the
two-block impulse test. The detector and action assumptions are in HAND_SOURCE.md. -/
namespace Loom.HandSource
open Lean.Grind

variable {K : Type} [CommRing K] {Home : Type}

/-- Sum the added central turns over successive contacts of one write. -/
def along (potential : Home → K) (here : Home) : List Home → K
  | [] => 0
  | next :: rest => (potential here - potential next) + along potential next rest

def finish (here : Home) : List Home → Home
  | [] => here
  | next :: rest => finish next rest

theorem endpoints (p : Home → K) (a : Home) (route : List Home) :
    along p a route = p a - p (finish a route) := by
  induction route generalizing a with
  | nil =>
    rw [along, finish]
    grind
  | cons b tail ih =>
    rw [along, finish, ih]
    grind

theorem ring (p : Home → K) (a : Home) (route : List Home)
    (closed : finish a route = a) : along p a route = 0 := by
  rw [endpoints, closed]
  grind

/-- An electric variation of one oriented seam changes its two endpoint
excesses oppositely. The two costs are equal at zero variation. -/
theorem local_price (left right m t : K) :
    m*((left+t)^2 + (right-t)^2) - m*(left^2+right^2) =
    2*m*(left-right)*t + 2*m*t^2 := by
  grind

/-- One home with an arriving and a departing fair bit. The sum of the
four squared changes is twice the squared impulse. -/
theorem second_moment (a : K) :
    (a-a)^2 + (a-0)^2 + (0-a)^2 + ((0:K)-0)^2 = 2*a^2 := by
  grind

/-- The chord error in a fixed path's Gaussian log likelihood ratio
after clearing the denominator two. -/
theorem chord (v r l h s x : K) (mix : x = (1-s)*l+s*h) :
    2*r*x-v*x^2 =
    (1-s)*(2*r*l-v*l^2) + s*(2*r*h-v*h^2) + v*s*(1-s)*(h-l)^2 := by
  rw [mix]
  grind

end Loom.HandSource
