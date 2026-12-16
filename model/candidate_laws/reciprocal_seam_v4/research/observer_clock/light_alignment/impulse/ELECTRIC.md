# Can the charge move inward as easily as it can move along the surface?

**The radial part of the charge response is below 6.4%
of the sum over three axes.** A constant spatial response
tensor proportional to the one measured by pulse
differences would give more than 32% under the local
radial rule below. No common change of length or clock
unit can repair that ratio.

[Settings fixed before this comparison](ELECTRIC_PLAN.md) ·
[Electric calibration](electric.py) · [Position detector](camera.py) ·
[Replay](experiment.py) · [Tests](test_impulse.py)

## Which position is reported?

Keep the [purchase, clock and charge](README.md) on
Level 4 of `20261203-electric-seams-v1`, seed 2026120113,
manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
All 5111 active observers compare signed responses
on 6787 links, with the opposite charge at 12 or 18.
Use the same rounded pulse corners. Include every
responsive link once. A quiet link contributes zero.

Let D take oriented differences between holders.
The pulse corner differences u have Dᵀu = 0, checked
in integers. Every gradient field therefore gives a
zero inner product with u. Rotating the directions
changes this test. Write n for the outward unit vector
of the midpoint of the two pulse corners and set
w = n × u on each responding link. A reversed frame
reverses all cross products along with the orthogonal
transformation. Lengths and tensor errors are invariant.
This is a choice of direction across each boundary.

Solve DᵀD X = Dᵀw with unweighted mean X equal to zero.
Observers can also recover these differences from the
[separate signed work probe](../remote/PROBE.md).
Let F be the gradient field of one whole pair divided
by its signed charge, with DᵀF = eⱼ−eᵢ. Then

    Σ_links F w = Σ_links F D X = Xⱼ−Xᵢ.

This holds because w−DX is orthogonal to every gradient.
Removing the two leaf parks does not affect a unit flow
between active sites. The replay grounds the network at
the other end of the address list, calculates the fields
for 1207 to 1197, 1430 to 288 and 1204 to 1189 and checks
all three differences to 10⁻⁹. It uses the calculated
electric response, with no sample of pair purchases.

Only .000578 of the squared norm of w is lost to closed
currents. The scales disagree. The electric coordinates
have RMS radius 93.5322 with equal active-holder weights.
The area-weighted pulse RMS radius is 34.2327. The
smallest electric radius exceeds 87. The pulse survey
and the electric reader give two distinct assignments.
Do not divide either one by a factor selected from
the measured charge response.

## Test all affordable inputs

Round X to units of 1/600000. Score radius ρ by
truncating |X| to the same resolution. Use the
[odd signs and positions](BOUNDS.md) first with
squared differences of X, then with squared differences
of ρ. Denote the two work curvatures by K and Kᵣ.
Their ratio compares the response to an outward
phase gradient with the sum for three fixed directions.

| Transfer rate | Credit | K | Kᵣ at most | Kᵣ/K below |
| --- | ---: | ---: | ---: | ---: |
| π/4 | .218 | 8.761 to 53.902 | .554 | .064 |
| π/8 | .185 | 4.723 to 27.772 | .284 | .061 |

Apply the scalar comparison to K+100(H−h),
−K+240(H−h) and −Kᵣ+4(H−h). All link differences
are computed on the specified integer readings.
This uses every oscillator and internal label and
all three [electric references](../return_field/README.md).
The scalar charge interval at each rate includes the
trace needed for the pulse conversion. The trace
alone leaves that comparison unresolved.

The radial comparison was added after inspecting the
control tensor. Test the following stronger hypothesis.
Use the same constant tensor Dₚ = Σ u uᵀ/(9 Σ Aᵢ)
for local response throughout the occupied region.
Assume a positive common conversion a such that

    K = a tr Dₚ,
    Kᵣ = a Σᵢ pᵢ nᵢᵀ Dₚ nᵢ,        nᵢ = Xᵢ/|Xᵢ|.

Here pᵢ are the measured position probabilities.
This is a local response to a radial phase gradient.
It requires more than a dispersion relation for
constant impulses. A finite-step nonlocal law, a
position-dependent tensor or a detector insensitive
to depth could violate it.

Every eigenvalue of Dₚ exceeds 1.13 by the integer
diagonal minus the absolute off-diagonal row sum.
The trace is below 3.492. The proposed ratio therefore
exceeds .32, contradicting both bands. A separate check
discards all odd signs and takes the largest address
coefficient g Σⱼ(ρᵢ−ρⱼ)². It gives Kᵣ below 1.642
at the original rate and .821 at half rate. Even
these weaker bounds divided by the respective lower
limits on K exclude .32. A full branch identification
with a = 1/E and E ≤ .218 would require E Kᵣ > 1.13.
The largest address alone gives E Kᵣ below .36.

The pulses themselves give a clue to this failure.
Applying their difference reader directly to the
radii of their own corners gives .01542 compared with
3.49117 for their three coordinates. Three components
can describe a surface whose radius barely varies.
The exclusion concerns these scores and this proposed
response. It does not exclude other radial information
in the records or prove a spatial dimension.

## Test the line with transverse writes cancelled

Use the [same independent vacuum control](README.md)
at both parks. Evaluate the diagonal curvatures and
the three sums of pairs of axes. Polarization recovers
the full tensor. A direct double commutator on the
complex input agrees with those six sign comparisons.

At both parks the ratio of the energy times the trace
to the pulse trace is 1.41558. The relative Frobenius
error is .93453. Both miss the registered one-percent
criterion. The eigenvalues of energy times the charge
tensor are .28796, 2.30800 and 2.34608. This calculation
uses the rounded electric assignment and the numerical
control input. The original controller and the charged
control have separate conclusions.

## Can one observer count positions instead of signs?

Use the [five-visit instrument](../../../../openwave/row_26/motion_reader.md)
on a fresh bank, on the same registered Level 4 path
2967, 2964, 2996, 2984, 3028. The lower starts at
2996. Keep the matched local write counts and the
calibrated colour inputs. The following coherent
connection to the charged system is supplied. No
claim is made that the unmodified seam routes it.

For either measurement let wₑ be that link's squared
difference and S the largest sum of incident weights.
At holder i split the incoming charge coherently
between incident links with amplitudes √(wₑ/S).
Keep the unused norm on a separate blank flag.
Store the link identity in mutually orthogonal records.
For e from i to j the two signal amplitudes are

    leftₑ  = √(wₑ/S) Uⱼᵢ ψᵢ,
    rightₑ = √(wₑ/S) ψⱼ.

On the first arm move the primary charge to j with its
usual transport. On the other arm leave it there.
Transfer the arm bit reversibly to the position of a
colour 2 at 2967 or 2984 in the receiver. Supply a
donor for the blank input. Keep the same spectator
records within each link, with no extra copy of the
starting address. The two arm states are orthogonal,
so the map preserves norm and inner products. Tracing
out the charge, field and link records leaves exactly
the two-position block of the five-visit calibration.
Its real coherence is K/(2gS) or Kᵣ/(2gS).

From five counts alone the calibrated inverse predicts
all five rates at counts six and seven on fresh copies.
A shorter comparison for the real part reads only the
frequency of the lower at 3028 at count five. Call its
two coherence coefficients r,s and put b = √(r²+s²).
Multiply the second arm by ±(r−is)/b. Subtract the
two frequencies and multiply by gS/b. This eliminates
the imaginary part and recovers the desired curvature.
Erasing the relative sign on half the copies preserves
both populations and removes the signal.

| Control at either park | Positive frequency | Negative frequency | Curvature |
| --- | ---: | ---: | ---: |
| Three axes | .693872 | .659093 | 28.58016 |
| Radius | .698250 | .687232 | .10124 |

These are calculated probabilities. The control checks
use both the direct five-holder propagation and the
calibrated inverse. Errors on the later predicted
rates are below 10⁻¹⁰. For a single curvature estimate
to .15 with 99% coverage, Hoeffding requires at most
159027448 independent inputs per sign for the trace
and 19880 for radius. This assumes exact gain and
transfer, and no such sample was taken. The held
control input stays in the vacuum throughout this
transfer, with the transverse writes cancelled.

On an accepted full-field input, settle purchase
first and bring available work above the base to
at least 8192. Switch to held prices for the transfer.
The input N norm is at most h+.647+6g. A single
displacement changes N on that input by at most
2√((h+1.25)/8)+1/8 in norm by the [write bound](../joined/RELEASE.md).
The same bound holds on the split vector because the
link weights leaving each site sum to at most one.
Including the final static price below .647 gives
held energy norm below 8. The high-energy probability
discarded by the transfer switch is below (8/8192)².
Since the final detector acts only on the fresh bank,
its effects commute with this projection. Count a
refusal as zero. Each position probability changes
by at most the discarded weight. Allow twice that
times gS/b on the curvature, below .0016 even for
the trace. The external receiver, arm preparation,
clock matching and recording costs are separate.

## Can a short count distinguish the predictions?

For **one** chosen reference and park at π/4, buy
at .218. Use the radial setting and compare counts at
3028 after five visits. Take 96 independent accepted
inputs per sign. Keep all failed purchases in the launch
log. After acceptance every failure to deliver scores
zero. The extension predicts positive frequency minus
negative frequency below .062, including the reserve
error. The joint local rule with a = 1/E and E ≤ .218
would require more than .564 through the same calibrated
reader. This comparison assumes the stated transfer
and pulse normalization under both hypotheses.

**A difference of at least 30 more positive-setting
arrivals contradicts the small-response prediction
at one-sided risk below .003.** A smaller difference
rejects the required large response at risk below .003.
For a gap d from the threshold 30/96, Hoeffding on the
two independent means gives exp(−96d²). At π/8 the
required difference exceeds one even before sampling.
No pair of position probabilities can achieve it.
This short test separates wide alternatives. It does
not estimate an unknown curvature to .15 precision.
The count thresholds were chosen from the calculated
bounds. These are prospective counts, with calibration
and phase errors excluded.
