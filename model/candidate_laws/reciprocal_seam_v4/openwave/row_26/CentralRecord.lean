import Mathlib.Data.Complex.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Two central preparations on the six-holder guide. The two entries of z are
unnormalized even and odd amplitudes on that history. True denotes odd.
The return statistics and the norm of one 64-reading block are inputs. -/

namespace ReciprocalSeam.CentralRecord

/-- Site amplitudes multiplied by √2, in order 290, 481. -/
def sites (z : ℂ × ℂ) : ℂ × ℂ := (z.1 + z.2, z.1 - z.2)

def pulse (z : ℂ × ℂ) : ℂ × ℂ := (-z.2, -z.1)

def feedback (target report : Bool) (z : ℂ × ℂ) : ℂ × ℂ :=
  if target = report then z else pulse z

def wrong (target : Bool) (z : ℂ × ℂ) : ℝ :=
  if target then Complex.normSq z.1 else Complex.normSq z.2

def score (z : ℂ × ℂ) : ℝ :=
  2 * Complex.normSq z.1 + 4 * Complex.normSq z.2

/-- A sign on 290 exchanges the amplitudes. The score change depends only
on the two weights even when their relative phase survives the measurement. -/
theorem switch (z : ℂ × ℂ) :
    sites (pulse z) = (-(sites z).1, (sites z).2) ∧
    score (pulse z) - score z = 2 * (Complex.normSq z.1 - Complex.normSq z.2) := by
  constructor
  · apply Prod.ext <;> simp only [sites, pulse] <;> ring
  · simp only [score, pulse, Complex.normSq_neg]
    ring

theorem mistaken (target report : Bool) (z : ℂ × ℂ) :
    wrong target (feedback target report z) = wrong report z := by
  cases target <;> cases report <;> simp [wrong, feedback, pulse, Complex.normSq_neg]

/-- Include all timely histories with their original weights and charge the
whole timeout mass. Four consecutive contractions bound the residual, including
the off-diagonal parity blocks. No conditioning on a successful return. -/
theorem output {ι : Type} (timely : Finset ι) (z : ι → ℂ × ℂ)
    (report : ι → Bool) (target : Bool) {late r₀ r₁ r₂ r₃ r₄ err : ℝ}
    (decision : (∑ h ∈ timely, wrong (report h) (z h)) + late ≤ 151 / 10^12)
    (initial : r₀ ≤ 1)
    (a : r₁ ≤ r₀/1024) (b : r₂ ≤ r₁/1024)
    (c : r₃ ≤ r₂/1024) (d : r₄ ≤ r₃/1024)
    (distance : err ≤
      (∑ h ∈ timely, wrong target (feedback target (report h) (z h))) + late + 5*r₄/4) :
    err < 153 / 10^12 := by
  simp only [mistaken] at distance
  linarith

/-- A marker block of mass 2/243 and the target lottery give the desired
signed variation of any one outcome. The other words retain their original
contribution. The same linear combination propagates both preparation errors. -/
theorem weak {odd even sampledOdd sampledEven rest : ℝ}
    (ho : |sampledOdd - odd| ≤ 153 / 10^12)
    (he : |sampledEven - even| ≤ 153 / 10^12) :
    |(rest + 2/243 * (499/512 * sampledOdd + 13/512 * sampledEven)) -
     (rest + 2/243 * ((odd + even)/2) + (odd - (odd + even)/2)/128)|
    ≤ (2/243) * (153 / 10^12) := by
  obtain ⟨ol, ou⟩ := abs_le.mp ho
  obtain ⟨el, eu⟩ := abs_le.mp he
  apply abs_le.mpr
  constructor <;> linarith

/-- A half exchange on 290,481 followed by a quarter turn on 290.
The same two operations select opposite signs on the two sharp starts. -/
theorem sharp :
    Complex.I * ((1 - Complex.I)/2) = (1 + Complex.I)/2 ∧
    Complex.I * ((1 + Complex.I)/2) = -((1 - Complex.I)/2) := by
  constructor <;> ring_nf <;> simp only [Complex.I_sq] <;> ring

/-- Squared modulus at one of the outer two folded slots. The other uses
−h. Here p=1 for even and −1 for odd, k is the central sign and h the
outer sign. The two squares are the quadratures before the final factor
of modulus 1/√2. -/
noncomputable def side (p k h : ℝ) : ℝ :=
  ((1+(1+p)*k+2*h)^2 + (1+(1-p)*k)^2)/32

noncomputable def centre (k : ℝ) : ℝ := (1+(1-2*k)^2)/16

/-- For either parity, independently average the two signs. The outer
sign is fair. The central sign is negative with probability r. -/
theorem weights (p r : ℝ) (hp : p^2 = 1) :
    (1-r)*(side p 1 1 + side p 1 (-1))/2 +
        r*(side p (-1) 1 + side p (-1) (-1))/2 = 7/16 - r/4 ∧
    (1-r)*centre 1 + r*centre (-1) = 1/8 + r/2 := by
  constructor
  · unfold side
    linarith only [hp]
  · unfold centre
    ring

/-- Every off-diagonal entry has one of these two averages when the same
third root acts on both members of a folded slot. -/
theorem erase (w c : ℂ) (root : 1+w+w^2 = 0) :
    (c+w*c+w^2*c)/3 = 0 ∧ (c+w^2*c+w*c)/3 = 0 := by
  have h : (1+w+w^2)*c/3 = 0 := by rw [root, zero_mul, zero_div]
  constructor <;> rw [← h] <;> ring

/-- Trace distance of the resulting diagonal mixture from the uniform
folded target. This fixes the setting within the stated family. -/
theorem bias (r : ℝ) :
    (2*|(7/16-r/4)-1/3| + |(1/8+r/2)-1/3|)/2 = |r-5/12|/2 ∧
    (1/8+r/2 = 1/3 ↔ r = 5/12) := by
  constructor
  · rw [show (7/16-r/4)-1/3 = -(r-5/12)/4 by ring,
      show (1/8+r/2)-1/3 = (r-5/12)/2 by ring,
      abs_div, abs_div, abs_neg]
    norm_num
    ring
  · constructor <;> intro <;> linarith

assert_no_sorry sharp
assert_no_sorry weights
assert_no_sorry erase
assert_no_sorry bias

assert_no_sorry switch
assert_no_sorry mistaken
assert_no_sorry output
assert_no_sorry weak

end ReciprocalSeam.CentralRecord
