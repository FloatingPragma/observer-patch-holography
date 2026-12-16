# A charged pair and a separated pair at the same frequency

**A shift of four calibrated phase steps permits a match on three of
four lines. The fourth requires five.** A single comparison of joint
seat probabilities after two writes tests each prediction. The step
size comes from independent electric readings. The contact strengths stay fixed.

[Raw probabilities](transfer_edge.json) · [Replay](transfer_edge.py) ·
[Checks and uncertainty](test_transfer_edge.py)

## 2a · Measure a beat without a parked phase reference

Use the eight [entry 1235 seats](../rest_reference/spatial_inputs.json)
on Level 202 r13952, release `20261203-electric-seams-v1`, seed 2026120202,
shot 0, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
These simulated follow-ups use one lower 5, one neutral upper 4, the
matching electric writes and a fixed exterior within each trial. Each
holder counts two continuing writes per sweep, even then odd links.

Let x be the lower seat, y the upper. Supply two normalized profiles on
x=0…3, y=4…7. Take A from one of the two
[compact lines](../rest_reference/branch_ratio.md) at cell pitch π.
Take B from a product of two low-frequency single-label waves with cell
pitches k and K−k, K=π−Q. Retain both seat parities. Each profile is a
restriction of an interior wave, renormalized on this rectangle.

Make a second copy of the amplitudes at (x+4,y−4) within the same
launch. Give the copy sign + for A and − for B, and divide each extended
profile by √2. This makes them orthogonal. On fresh trials launch their
equal superposition with B phase z = 1,i,−1,−i. All attempts count.
Holders 1370901768 and 1370899724 compare the joint event (2,6) at
release or two writes later. Also ask for (0,4) at release. On each
question form C = Σ conjugate(z) Pr(event | z)/4.

* The phase of C(0,4)/C(2,6) at release reads Q independently of the
  temporal comparison. Both labels shift by one cell.
* At (2,6) take −arg(C_after/C_before). This gives the separated
  frequency minus the compact frequency, in radians per sweep on the
  short lift. Any phase common to the whole sweep cancels.

The backward alternatives after the odd turn are {1,2} and {5,6}.
After the even turn they fill just the original rectangle. The two
labels never share a contact on these histories. Thus the complete
56-placement simulation at this exit tests exactly the local wave
equation of each supplied profile, up to the compact-line residual.
The [open-tail check](../rest_reference/test_branch_ratio.py) bounds
that residual by 10⁻¹⁰ before restriction. The tested compact component
has modulus above .1 there, so its phase error is below 2·10⁻⁹.
Randomizing the relative phase erases the contrast.

## 1 → 2a · Exclude every split below the first allowed step

Read p and a from the [sharp returns](../rest_reference/sharp_return.md)
R₂,R₄ on the same eight seats with the lower alone, using the checked
positive sign for a. On the uniform continuation the single-label
half-traces give

    cos A₁ = a − p cos k,      cos A₂ = (1 − cos(K−k))/2.

The [two-turn dispersion](../rest_reference/branch_ratio.md#1--2a--why-these-are-the-same-two-lines)
puts the four separated frequencies at π ± A₁ ± A₂ after one common
phase subtraction. Let t=sin(Q/2). For every k,

    cos A₁ + cos A₂ ≥ a + 1/2 − √((p−1/2)² + 2p t²) = h.

This is the amplitude bound for the sum of the two cosines in k.
Here h>0, so A₁+A₂<π. The nearest angle to zero modulo a turn is
π−A₁−A₂. Using the cosine sum identity bounds its minimum over all
splits below by L. Taking k=K/2 gives the upper bound U.

    L = 2 asin(h/2),    U = π − acos(a−pt) − acos((1−t)/2).

Subtract the measured equal-split beat at Q=0 from U(0) to get the
compact frequency Ω. Scan Q=6χn with χ from the
[sharp price calibration](scale_action.md). One step is the phase
gradient per cell for a unit [electric displacement](pair_vertex.md).
Here it sets the launch spacing only. No pulse changes the field during
the two writes. As a check on units, the two single-lower records give
2w=acos(a−p) and absolute detuning 2w√(1−p/sin²w) on the short contact
branch. The detunings 1/36 and 1/12 differ by 6χ=1/18.

L decreases throughout the scan. A positive L−Ω excludes any match
at that step and all smaller shifts. A negative U−Ω permits a match
since at k=π the separated frequency exceeds Ω. Solve for one such k
from the calibrations alone, then hold it fixed in a new fringe trial.

| Field | Compact line | U−Ω at n=3 | n=4 | n=5 | First allowed n | Held k |
|---:|---|---:|---:|---:|---:|---:|
| −1 | low | .030329 | −.000651 | −.031300 | 4 | 1.515053 |
| −1 | high | .019789 | −.011191 | −.041840 | 4 | 1.688077 |
| 0 | low | .040874 | .009922 | −.020701 | 5 | 1.740755 |
| 0 | high | .009372 | −.021580 | −.052204 | 4 | 1.779335 |

All twelve equal-split beats agree within 10⁻¹¹ and all four new beats
are below 10⁻¹¹ in magnitude at unrounded k. At n=4 on the first line,
changing only the split to k=π/2 gives **+.001986** at the same Q.
This sign reversal requires no change in the interaction.

**Resolution.** All contrasts exceed .014. Absolute error 10⁻⁷ per
probability costs at most 2 asin(10⁻⁷/.014) < .0000143 in either angle.
With fixed profiles, 1.01·10⁻⁸ on each sharp return and 7·10⁻⁸ on χ,
the interval test allows .000015 on the base beat and on the pitch
comparison. At the excluded settings L−Ω stays above .008. At the
allowed ones U−Ω stays below −.0006. These are required accuracies,
not measured sample errors.

**Scope.** The eight seats test a local phase comparison. Interpreting
the scan as an elastic threshold assumes the uniform infinite
continuation, additive cell pitch and the two calibrated free branches.
A frequency match establishes kinematic access. It gives no transition
probability, decay rate, absolute energy or identification of the
lightest charged excitation. Physical momentum calibration and a change
of coupling after accounting for the available channels remain open.

Run from the repository root with
`.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.openwave.row_23.transfer_edge`.
