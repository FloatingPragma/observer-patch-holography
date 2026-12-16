# Two prepared clocks on one release

**2a · A held return.** With one positive at G, P and Q predict that
launching instead at J gives a J hit after three returns with probability
**.15888–.16883**. The independent [terminal sample](../row_04/rail_tag.json)
gives 687000/4194304 = .16379. Marking the two intermediate positions
gives .23477, outside the prediction even with the sample allowance .00117.

**2b · Comparing clocks.** On one pair of modes the J clock advances
**.8858–.8904** modular units per G unit. A closed electric circulation
takes this to **1.1227–1.1298**. Every spectral spacing stays fixed.
Two lines give incompatible factors for a common change of lapse.

[Calculation](shared_lapse.py) · [Receipt](shared_lapse.json) ·
[Controls](test_shared_lapse.py) · [Calibrated field bins](rail_match.md)

## Same attempts, separate questions

Use the [eleven-home release](../row_04/rail_tag.md), Level 202 r3000,
`20261203-electric-seams-v1`, manifest
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
These are simulated follow-ups. G (1597177767) starts with colour 1,
all other homes vacant, zero guide flux and one outward third at G.
Repeat the five continuing writes including waits with transverse
fields parked. Stop on fresh copies with no intermediate marks.
After three held field writes read P's G bin (0) and Q's J bin
(−133059 millionths, J = 1597177432). Both indicators use the same
terminal placement, including neither. Their exclusivity is built into
the sampler. The independent calibration is the signed field transfer
with zero magnetic difference, not a second sample of the same charge.

Take two matched appointments separated by one to three whole returns.
For each, take 1024 cohorts with 0 through 1023 extra returns.
The starts 4 and 7 are withheld from the decoder. The signed multipliers
\(z_i\) of one return come from the calibrated gate law, in increasing
principal phase order indexed from zero. No eigenvectors enter the fit.
The phase convention and short window remove conjugation and wrap choices.

## A second reference from the first launch

For mode i write \(w_{hi}=|\langle h|i\rangle|^2\). Prepare a reference
by launching at h and waiting a randomized number of whole returns.
For each distinct pair take \(d=|\arg(z_j/z_i)|\),
\(m=\lceil\pi/(2d)\rceil\). Draw independently from 0, m, 2m with
weights \(1,-2\cos(md),1\), then wait the sum (at most 288).
Each pair's mean phase vanishes by the quadratic identity. The reference
has exactly the diagonal weights above. The J preparation keeps the same
outer boundary, hence starts with −1 on GA and AJ in the original arm.

Fit the 110 ordered frequencies \(z_j/z_i\) and a constant to each hit
frequency series. The coefficient magnitude at h for a G launch is

\[
 A_{h,ij}=\sqrt{w_{Gi}w_{Gj}w_{hi}w_{hj}}.
\]

This follows by squaring the transition amplitude. Consequently
\(B_{ij}=A_{J,ij}^2/A_{G,ij}=w_{Ji}w_{Jj}\). Take a,b,c = 4,5,8.
On the a,b matrix unit the reference generates phase
\(t g_h\) with \(g_h=\log(w_{ha}/w_{hb})\). Read \(g_G\) from
\(\log(A_{G,ac}/A_{G,bc})\), and \(g_J\) from \(\log(B_{ac}/B_{bc})\).
The same line's coefficient at the second appointment divided by its first
gives each observer's phase advance. Thus \(t_J/t_G=g_G/g_J\) for a
common advance. G predicts .24241–.24562 J units. Q's own phase and
a separate J-launch calibration of the J log gap give .24313–.24508.
The phase agreement is the timing check. Reusing one fitted gap on both
sides would only check that phase. Shifting Q's stop one return gives a
phase discrepancy above .21 radian.

For the held probability, normalize the eleven numbers \(B_{ai}\) with
the missing diagonal filled by \(B_{ab}B_{ac}/B_{bc}\). These are
proportional to the J weights, so the squared modulus of their normalized
sum against \(z_i^3\) predicts the J return. Positive scalar gains and
constant backgrounds per listener cancel in both inversions. Misclassified
placements and arbitrary mixing of bins need separate calibration.

## A field change that preserves all beats

Add one oriented electric circulation on face 5 of the
[registered chart](eleven_faces.json), including the frozen exterior.
Its only guide changes are +1 on GA and AJ. Divergences and initial
occupations stay fixed. Subtract the new matched stopped G blank at
each panel. By linearity this leaves the same position bins. The
circulation changes the exterior flux individually and is a deliberately
different preparation.

On a placement j the guide price is the squared flux sum divided by 108.
Adding the path GAJ changes the sum by 2 at G, −2 at J and zero
elsewhere. Thus the two leaf prices exchange. To see why every beat
survives, follow a unit-modulus eigenmode for one complete return. Each
leaf interacts once with A and otherwise gains only phase. Its incoming
amplitude is uniquely determined by the incoming amplitude at A. Indeed
the self coefficient of the two-seat turn has modulus below one, so the
leaf return equation is invertible. The leaf leaves with unchanged
modulus, hence A does too by unitarity. The two leaf visits are
consecutive at A. Their scalar factors commute, so swapping the prices
preserves the solution on the remaining visits and exchanges the two
leaf magnitudes. Reversing the swap gives the inverse correspondence.
All eigenphases agree, the G and J spectral weights exchange, and their
self-return probabilities exchange at every age. This proof makes no
reciprocity claim about directed G-to-J amplitudes.

For a,c use the same calculation with b as third mode. Even allowing a
different fixed clock conversion per line and home, a common lapse change
would multiply both J/G ratios by the same factor. The measured factors
are **1.260–1.276** and **3.718–4.019**. The changing reference weights
already explain the split. Keeping the original gaps as fixed scale
standards would instead give unchanged rates. The two-mode clocks therefore
calibrate a comparison of prepared references. Neither a universal proper
time nor light bending by this source follows.

## Precision

Use \(2^{27}\) independent attempts per lag. For a complex filter row f
the allowance is \(.00036\|f\|_2+10^{-9}\|f\|_1\), including rounding
of input probabilities. Hoeffding on the two quadratures at threshold
\(.00036\|f\|_2/\sqrt2\) and a union over 54 scores give failure below
.000007. The earlier terminal sample has its own .0005 bound.
Use magnitude intervals and add phase radii \(\arcsin(e/|C|)\) at the two
dates for score error e. For the J prediction use midpoint amplitudes
with the sum of half-widths as radius and bound the normalization separately.
These are sampling allowances conditional on the signed spectrum and
calibrated bins. The numerical filter residual is checked below
\(10^{-11}\). Replay with
`python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.shared_lapse`.
