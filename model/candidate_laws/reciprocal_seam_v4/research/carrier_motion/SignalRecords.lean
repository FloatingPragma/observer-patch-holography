import ObserverPatchHolography.Provenance.FiniteCausetCompiler
import ObserverPatchHolography.Provenance.CausalInterval
import Time.ClockReadout
import Mathlib.Util.AssertNoSorry

/-! Two end clocks and the comparison visits of a five-holder release.
The rank below indexes one display order. It is never a duration. -/

namespace ReciprocalSeamV4.SignalRecords
open OPH.Provenance OPH.D1Time

noncomputable section
open scoped Classical

abbrev Visit := Fin 24
abbrev Owner := Fin 5

/-- Within each repeat the displayed contacts are BC, AB, CD, DE. -/
def lower (e : Visit) : ℕ :=
  if e.val % 4 = 0 then 1 else if e.val % 4 = 1 then 0 else e.val % 4

def participates (h : Owner) (e : Visit) : Prop :=
  h.val = lower e ∨ h.val = lower e + 1

/-- Each meeting cites its participants' preceding meetings only. -/
def cites (e f : Visit) : Prop :=
  e.val < f.val ∧ ∃ h : Owner, participates h e ∧ participates h f ∧
    ∀ b : Visit, e.val < b.val → b.val < f.val → ¬participates h b

theorem rankBound {e f : Visit} (p : cites e f) : e.val < f.val := p.1

abbrev logbook := FiniteCausetCompiler.log cites Fin.val rankBound

theorem certified (a b : Visit) :
    logbook.GeneratedBefore a b ↔ Relation.TransGen cites a b :=
  FiniteCausetCompiler.generatedBefore_iff_transGen cites Fin.val rankBound a b

theorem orderAndIntervals :
    (∀ e, logbook.GeneratedBeforeEq e e) ∧
    (∀ a b c, logbook.GeneratedBeforeEq a b → logbook.GeneratedBeforeEq b c →
      logbook.GeneratedBeforeEq a c) ∧
    (∀ a b, logbook.GeneratedBeforeEq a b → logbook.GeneratedBeforeEq b a → a = b) ∧
    (∀ a b, (logbook.interval a b).Finite) :=
  logbook.finiteCausalSetAxioms

theorem separateReads :
    ¬logbook.GeneratedBefore 1 2 ∧ ¬logbook.GeneratedBefore 2 1 := by
  constructor
  · intro h
    cases (certified 1 2).mp h with
    | single h =>
      obtain ⟨_, u, a, b, _⟩ := h
      have ha : u.val = 0 ∨ u.val = 1 := a
      have hb : u.val = 2 ∨ u.val = 3 := b
      omega
    | tail h p =>
      have lt := logbook.rank_lt_of_generatedBefore ((certified _ _).mpr h)
      have rt := p.1
      change 1 < Fin.val _ at lt
      change Fin.val _ < 2 at rt
      omega
  · intro h
    have lt : (2 : ℕ) < 1 := logbook.rank_lt_of_generatedBefore h
    omega

/-- A and E count in their own appointments. The supplied matched
visit protocol gives 2,5,... and 3,6,... in continuing writes. -/
def lag : PositiveAffineClockMap := ⟨1, 1, by norm_num⟩

theorem matchVisits (k : ℝ) : lag.map (3*k-1) = 3*k := by
  simp [lag, PositiveAffineClockMap.map]

theorem onlyAffineMatch (c : PositiveAffineClockMap)
    (one : c.map 2 = 3) (two : c.map 5 = 6) : c = lag := by
  apply PositiveAffineClockMap.eq_of_map_eq_at_two_points c lag
    (by norm_num : (2:ℝ) ≠ 5) one two
  · norm_num [lag, PositiveAffineClockMap.map]
  · norm_num [lag, PositiveAffineClockMap.map]

/-- Clock gain and time zero cancel when each clock uses its own
reference exposures. A comparison of mean times involves no simultaneity. -/
theorem localCalibration (c : PositiveAffineClockMap) (a b t : ℝ) (h : b ≠ 0) :
    (c.map (a+b*t) - c.map a)/(c.map (a+b) - c.map a) = t := by
  have den : c.map (a+b) - c.map a = c.scale*b := by
    unfold PositiveAffineClockMap.map
    ring
  rw [den]
  apply (div_eq_iff (mul_ne_zero c.scalePositive.ne' h)).mpr
  unfold PositiveAffineClockMap.map
  ring

/-- The four measured first-arrival frequencies isolate the orthogonal
weight even when either or both launches can be blank. -/
theorem leftReader (x y s u : ℝ) :
    let a := (x+s+u)/4
    let b := y/8 + 7*s/32 + 5*u/32
    let c := x/64 + 9*y/32 + 95*s/512 + 105*u/512
    let e := 29*x/256 + 35*y/512 + 9679*s/131072 + 10481*u/131072
    (1141564*a - 1523856*b + 1334336*c - 2703360*e)/104761 = u := by
  dsimp
  ring

theorem rightReader (x y s u : ℝ) :
    let a := x/8 + y/4 + 3*(s+u)/8
    let b := 9*x/32 + 27*(s+u)/128
    let c := 9*x/64 + y/64 + 211*s/2048 + 207*u/2048
    let e := 131*x/2048 + 29*y/256 + 26307*s/524288 + 32951*u/524288
    (-166960*a + 7867712*b - 16809216*c + 2686976*e)/66881 = u := by
  dsimp
  ring

/-- On trials with two marks these clocks have unequal sensitivity. -/
theorem capped (u : ℝ) :
    let a := 5 - 4*(1/4) - 3*((7-2*u)/32) - 2*((95+10*u)/512) - (599+134*u)/8192
    let e := 5 - 4*(3/8) - 3*(27/128) - 2*((211-4*u)/2048) - (2859-536*u)/32768
    a = 23753/8192 + 541*u/4096 ∧ e = 84341/32768 + 83*u/4096 := by
  dsimp
  constructor <;> ring

/-- Once the two self trials have measured the transmissions,
one extra bin at each end suffices for this pair. -/
theorem shortRead (m n u : ℝ) :
    let x := m*(1-n)
    let y := n*(1-m)
    let s := m*n-u
    (x+s+u)/4 = m/4 ∧
    x/8+y/4+3*(s+u)/8 = m/8+n/4 ∧
    y/8+7*s/32+5*u/32 = n/8+3*m*n/32-u/16 ∧
    9*x/64+y/64+211*s/2048+207*u/2048 =
      9*m/64+n/64-109*m*n/2048-u/512 := by
  dsimp
  exact ⟨by ring, by ring, by ring, by ring⟩

def weight (m v w : ℝ) : ℝ := m^2*(v+w-2*v*w)/2

/-- The balanced input cannot distinguish the preparations. The
self trial measures a different coefficient off the midpoint. -/
theorem balanced (m w : ℝ) :
    weight m (1/2) w = weight m (1/2) (1/2) ∧
    weight m w w = m^2*w*(1-w) ∧
    weight m (1/2) w - weight m w w = m^2*(w-1/2)^2 := by
  unfold weight
  exact ⟨by ring, by ring, by ring⟩

/-- One signed comparison is enough once the second reference is used. -/
theorem signedDepth (m w : ℝ) (hm : m ≠ 0) :
    let d := weight m (4/5) (1/2) - weight m (4/5) w
    d/16 = 32*(d/512) ∧ 1/2+160*(d/16)/(3*m^2) = w := by
  dsimp [weight]
  constructor
  · ring
  · field_simp
    ring

theorem diameter (v w : ℝ) :
    (v+w-2*v*w)^2-4*v*(1-v)*w*(1-w) = (v-w)^2 := by ring

theorem separation (m : ℝ) :
    weight m (1/2) (4/5)^2*16 =
      25*weight m (1/2) (1/2)*weight m (4/5) (4/5) := by
  unfold weight
  ring

assert_no_sorry shortRead
assert_no_sorry balanced
assert_no_sorry signedDepth
assert_no_sorry diameter
assert_no_sorry separation
assert_no_sorry certified
assert_no_sorry orderAndIntervals
assert_no_sorry separateReads
assert_no_sorry matchVisits
assert_no_sorry onlyAffineMatch
assert_no_sorry localCalibration
assert_no_sorry leftReader
assert_no_sorry rightReader
assert_no_sorry capped

end
end ReciprocalSeamV4.SignalRecords
