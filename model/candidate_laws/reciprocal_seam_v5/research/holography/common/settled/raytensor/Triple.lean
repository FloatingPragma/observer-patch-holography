import Journal

/-! Entropy of the public wait and disclosure slots. The pilot and
    the independent ticket remain private. -/
namespace V5Common.Triple

noncomputable section

def mixed (x : ℝ) := 1 - ((1+x)/2)^3 - ((1-x)/2)^3

theorem threeAxes (x y z : ℝ) :
    (mixed x + mixed y + mixed z)/3 = (3-(x^2+y^2+z^2))/4 := by
  unfold mixed
  ring

variable {ι κ : Type} [Fintype ι] [Fintype κ]

/-- The constant term survives if the transferred activation is not centred. -/
theorem contrast (w z v : ι → ℝ) (t h : ℝ)
    (centre : h = 4 * ∑ i, w i * ((8-2*z i)/7) * v i) :
    ∑ i, w i * ((t*(3-z i)/4)*v i) =
      t*(7/32)*h - t/4 * ∑ i, w i * v i := by
  rw [centre, ← mul_assoc (t*(7/32)) 4, Finset.mul_sum, Finset.mul_sum,
    ← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro i _
  ring

/-- h is the exit-four response to a single admitted comparison at the origin. -/
theorem rate (c : ℝ) (m : κ → ℝ) (a : κ → ι → ℝ) (w z : ι → ℝ)
    {p : ι → ℝ → ℝ} {v : ι → ℝ} {t h : ℝ}
    (mass : ∀ j, ∑ i, a j i = 1)
    (gate : ∀ i, ∑ j, m j * a j i = w i * (t*(3-z i)/4))
    (ref : ∀ i, p i 0 = 1/2) (dp : ∀ i, HasDerivAt (p i) (v i) 0)
    (zero : ∑ i, w i * v i = 0)
    (centre : h = 4 * ∑ i, w i * ((8-2*z i)/7) * v i) :
    HasDerivAt (fun x => Journal.entropy c m a (fun i => p i x))
      (Real.log 2 * (t*(7/32)*h)) 0 := by
  have r := Journal.prefix_rate c m a w (fun i => t*(3-z i)/4) mass gate ref dp
  rw [contrast w z v t h centre, zero, mul_zero, sub_zero] at r
  exact r

/-- C is the independently supplied normalized fixed-volume contraction. -/
theorem fixedVolume {S : ℝ → ℝ} {t h R s C : ℝ}
    (reports : HasDerivAt S (Real.log 2 * (t*(7/32)*h)) 0)
    (ticket : t = 128*R^4*s/35) (ruler : C = 4/5*R^4*s*h) :
    HasDerivAt S (Real.log 2 * C) 0 := by
  have eq : t*(7/32)*h = C := by rw [ticket, ruler]; ring
  rw [eq] at reports
  exact reports

assert_no_sorry threeAxes
assert_no_sorry contrast
assert_no_sorry rate
assert_no_sorry fixedVolume
#print axioms rate
#print axioms fixedVolume

end
end V5Common.Triple
