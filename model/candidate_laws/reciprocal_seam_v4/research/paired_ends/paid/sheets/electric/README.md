# What can a neutral detector weigh?

**On the [two-sheet guide](../README.md), L and R infer a common
rest energy between .29432 and .29487 radians per T.** Each uses
[energy returned by one moving charge](RELEASE.md). A second
measurement below uses interference at rest. The registered
[v4 two-charge comparison](CUT.md) violates the independent-motion
assumption of the guide. Neither calculation identifies an electron.

[Design](PLAN.md) · [Contact](contact.py) · [Trials](records.py) ·
[Reader](read.py) · [Independent matrices](test_contact.py) ·
[Scalar identities in Lean](Visitor.lean)

## Which work does the visitor measure?

On separate copies L adds a lower and R removes one from the
filled reference. Each bank counts T = 256 continuing records
including waits on its own matched clock. Use radians per T
throughout. Retain the [absolute work instrument](../../packet/POINTER.md)
with a cosine pointer of half-width 10⁻⁵. Admit a signed switch
cost between zero and one. The gate isolates one rest doublet
and the emitter selects the positive third-axis spin. Admission
is about .00806. Refusals alone cost about 76.95 at L and 76.85
at R per offer, including their probabilities.

Collect one normalized seat on the receiver's sheet as specified
in the design. Its occupation n is either zero or one. Freeze the
free evolution during the two contacts. For twelve local counts
apply the electric price (f−3n)²/108 with visitor flux f = 0 or 3.
The visitor starts in the symmetric combination. The antisymmetric
combination lies Δ = 1/2 lower. The contact preserves the visitor
label with amplitude exp(−i/2) cos(1/2). On changing the label it
applies a reflection V = 2n−1 up to a common factor of squared
magnitude p = sin²(1/2). Swapping the flux arms implements the
inverse up to phase.

Translate the store by minus the combined target and visitor energy
change. The two paths with the same final energies translate it by
the same amount. Keep it coherent between contacts. The switch,
storage, phase reference and compensation of free evolution are
supplied apparatus. The experiment accounts for energy transfers
under these ideal operations. It gives no cost model for building
or resetting the apparatus.

Write uᵢ for the squared overlap of the seat with mode i and a for
its total occupied weight. Acting on a determinant, n removes one
occupied mode and inserts one mode. Orthogonal replacements add in
probability. Conditional on the flip, the work law has weight
(2a−1)² at zero and weight 4uᵢuⱼ at Eⱼ−Eᵢ for every occupied i and
vacant j. A common fee cancels. The [matrix check](test_contact.py)
computes the contact on all 16 configurations of a four-mode example
and separately propagates the full 32-component guide at each pitch.

## Read the energy before opening the work bins

Let C(t) be the mean of exp(−itW) over this conditional work law.
Wait tT, multiply the lower visitor amplitude by γ and undo the
contact. The two flip paths differ by the order of reflection and
free evolution. Their combined probability is

    Pγ = 2p(1−p) − Re(γ Z),    Z = 2p(1−p) exp(iΔt) C(t).

Use γ = 1, −1, −i, i. The two pair differences recover Z. For the
empty calibration C = 1. In the filled reference, opposite pitches
cancel the odd longitudinal part of the spectral projector.
Each sign has weight rⱼ/2 at magnitude Eⱼ with Σ rⱼ = 1.
Set B = Σ rⱼ exp(−itEⱼ). Then C = B². Loading either sign at
rest changes the two factors to B + r₀ exp(imt) and B − r₀ exp(−imt)
in either order. The elastic weight r₀² cancels their cross term
in r₀². Consequently

    C_loaded − C_sea = 2i r₀ sin(mt) B,
    −(Z_loaded − Z_sea)² / (4 Z_sea Z_empty) = r₀² sin²(mt).

Check the phase of this ratio. Its positive square root G at
t = 1.5 and 3 gives cos(1.5m) = G(3)/(2G(1.5)) on 0 < m < 1.
Both banks predict the held gains at 2, 4 and 5. The other spin
leaves the fringe unchanged. Replacing the spin contraction by
the magnitude times the identity retains the energies and fails
the phase check. Shifting low signed energies outwards by 4π
after preparation preserves every sampled fringe and removes the
first absolute pair line. The echo alone cannot select the branch.

| Reading | L | R |
| --- | ---: | ---: |
| m from echoes | .29064 to .29814 | .28649 to .30380 |
| r₀ | .001493 to .001534 | .000651 to .000692 |
| Predicted fall in conditional mean work | .000868 to .000915 | .000373 to .000421 |
| Observed fall | .000763 to .001031 | .000259 to .000527 |
| Independent signed debit, approximately | .38455 | .20455 |

For each magnitude Eⱼ, loading moves weight r₀rⱼ from Eⱼ+m to
Eⱼ−m. This predicts a fall 2mr₀ and removes weight r₀² at 2m.
A fresh visitor measures W by adding Δ to its store loss on a flip.
Keep the idle counts and every work bin in steps of 1/64 through
two, with the tail pooled. Three independent uniform threshold
meters on [−1,511] measure target gain, visitor change and store
loss including idle visits. Their means balance. The mean test
also passes with Δ = 1, a fee of −.055, a slower normal speed
or three quarters of the internal coupling.

**The positive-work blocking test fails in one setting.** On
the ordinary guide the pair windows lose their counts, and the
other spin restores them. At weaker coupling R sees about
4.52 × 10⁻⁷ before loading and 5.65 × 10⁻⁷ after loading in bins
27 through 30. A transition at Eⱼ−m enters the same bin as 2m.
The [reverse measurement](RELEASE.md) distinguishes these events.

## Reproduce the comparisons

From the repository root in PowerShell, each of the first three
commands accepts `--raw` for the synthetic records.

```powershell
$mod = "model.candidate_laws.reciprocal_seam_v4.research.paired_ends.paid.sheets.electric"
python -m $mod
python -m "$mod.recoil"
python -m "$mod.patch"
python -m "$mod.cut"
```

Generate counter totals from the calculated probabilities with
the seeds and trial numbers in the linked designs. These are
synthetic draws. No archived detector collected 2⁵⁴ trials per tap.
For 65,536 marginal comparisons use L = log(2 × 65536/.01).
Bound a binary frequency by √(L/(2N)) plus 10⁻¹¹ numerical allowance
in the echo test. The complex radius is √2 times this error. Add
the angular half-widths of the resulting disks and bound moduli by
their endpoints. For sparse bins bound the square root of frequency
within √(L/N), by the binomial relative entropy bound on squared
Hellinger distance. These joint 99% sampling margins assume fresh
independent trials and the declared instruments. They omit systematic
calibration errors. The direct switch and colour comparisons use
the [sheet reader's own margins](../reader.py).
