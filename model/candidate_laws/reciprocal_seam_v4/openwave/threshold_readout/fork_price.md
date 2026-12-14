# A static charge response can change sign at a fixed contact strength

**A phase at 0 changes the charge reading at 8 by −.055726 on the first
stationary line and +.291167 on the second. Combining this with the
response at 0 gives the same crossing probability .49976143 on all seven
lines.** An independent one-count experiment predicts the transmitted
response, including its sign. Changing both contact strengths breaks the
original prediction. Mixing two preparations can fake a change.

**2a Observer measurements (effective quantum fields).** The response at holder 8 can reverse sign at a fixed contact strength. Changing the prepared line supplies no independent length or momentum scale.

[Measurement](fork_price.py) · [Readings](fork_price.json) ·
[Independent stationary test](test_fork_price.py) · [Earlier path](extent.md)

## A fork with an unavoidable electric cost

Use the registered [v4 release](../../SPEC.md#the-local-comparison) on
Level 1, seed 2026120113, release 20261203-electric-seams-v1, manifest
SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.
This is a simulated follow-up on deposited wiring. Start with a lower at
4 and identical colours at 0,8,7,6,20,78. The active tree is

    count A   4→7    20→78
    count B   4→0     7→6
    count C   4→8     6→20.

Each holder records each count including waits. Repeat ABC as one sweep.
Initial readings in thirds are −1 leaving 4 and −2 on the other three
edges. Park the faces and exterior. A lower at 3 and the oriented exterior
paths in the receipt close every outward sum. Keep all writes.

At a degree-three junction with all gateways active the balanced path
calibration is impossible. To make every hop of the lower cost zero
electric change, a cut from its current site must satisfy (F+4)²=F².
Three such outgoing readings would sum to −6, whereas a lower requires
−3. Equal outgoing readings here therefore give −1. The lower leaving
4 costs 8χ more each count anywhere on the arms. No assumed value of
that cost enters the response inversion.

## The observer test

Supply one pure stationary sweep mode at a time. At release measure
the lower frequencies p at 0 and b at 4 on independent copies. At 0
give the lower alone phase −i or +i. At each later sweep n ask 0 and
8 if the lower is there. Keep every attempt. Half the difference
between the two frequencies at j equals the derivative yⱼ(n) at zero
of a phase exp(−ix) on 0, since the pulse has just two alternatives.

Define Rⱼ as the Abel sum over n ≥ 1 of yⱼ(n). This is the static
response to the same phase repeated every sweep. More precisely let
U be the unperturbed sweep, A the lower projector at 0 and Bⱼ the one at j.
For a simple line v of angle θ the derivative of its continuation under
U exp(−ixA), along any other line of angle θ+d, is the corresponding
component of −i A v divided by exp(id)−1. This is the Abel sum of
−i exp(−ind) A v in that component. The parallel component drops out
of the probability. Thus Rⱼ equals the derivative of the stationary
occupation. It is also a mixed second derivative of the sweep phase
with respect to two endpoint phases, since its first derivative is
the corresponding occupation. Only single pulses are used in the trial.

## Remove the response of the rest of the guide

Write T for the visit transition probability between 4 and either leaf
and D for the sweep amplitude of staying at that leaf. Both leaves
have identical D, including all waits, and |D|²=1−T. Each edge acts once
on a tree. Stationarity of the total probability on one side forces zero
net transfer on that visit. Thus every position frequency is constant
through the sweep, also on a line continued under the repeated phase.

Let λ be the continued sweep multiplier. At a leaf, the amplitude
returning to itself is D times the launch amplitude with its phase.
The only other input at its visit has magnitude √b and transmission
magnitude √T. Thus for the two occupancies p₀,p₈ at the continued setting

    p₀/b = T / |λ − D exp(−ix)|²,     p₈/b = T / |λ − D|².

At zero write z=D/λ, P=p/b. Logarithmically differentiate the ratio.
All changes of the common line and all changes of the hub population
cancel. This gives

    P = (1−|z|²)/|1−z|²,     J = (R₀−R₈)/p = 2 Im z / |1−z|².
    P+iJ = (1+z)/(1−z),     T = 4P / [(1+P)²+J²].

The interior can affect both responses strongly. It drops out of T.
No absolute phase or choice of whole turns is needed. The result holds
for matched leaves on any such single-marker tree on a simple line
with nonzero populations and T>0.

**Hold out all reports at 8.** Start a separate copy sharply at 4 with
B next. Its one-count frequency at 0 gives T directly. On the line,
interference at the first stop gives y₀(1) = 2p Im z. Hence predict

    R₈ = R₀ − y₀(1) P/T.

| Line in receipt order | R₀ | R₈ | T inferred |
|---|---:|---:|---:|
| 1 | −.385620 | −.055726 | .49976143 |
| 2 | −.011034 | +.291167 | .49976143 |
| 3 | −.360068 | −.164881 | .49976143 |
| 4 | +.614126 | −.026236 | .49976143 |

The full seven-line prediction misses by less than 10⁻⁹ at nominal
probabilities. Reducing g at just the two leaves to 3π/16 gives
.30851380 throughout. The second-line transmitted response becomes
+.420353. In contrast, pooling the first two registered lines equally
before inversion gives .493694. The pure-line hypothesis matters.

## Precision and scope

Divide each receipt row by 10¹⁰. Read in order the simulated line angle
relative to the common hub electric phase, p,b, the integrated frequencies
at 0 and 8 for −i and then +i, and the first frequencies at 0 for −i,+i.
For each integrated entry sum the frequency up to M sweeps and average
over M the sum of eight independent uniform integers 0…95. Use fresh
copies to every stop, at most 760 sweeps. These sums are not probabilities.

The computed circular separations exceed .22 radian in both models.
Use this spectral bound as a calibration assumption. For a nonzero
difference d the omitted geometric tail has magnitude at most
1/[2s(96s)⁸] with s=sin(.22/2), by averaging its first phase.
The sum of absolute coefficients in y is bounded by twice the product
of the standard deviations of the two projectors, at most 1/2. The
response error is below 4×10⁻⁷ including the tail, rounding and 10⁻⁹
absolute error per raw probability over mean delay 380. Here p>.021,
b>.037, P<11, |J|<5.2. Thus P costs at most 12×10⁻⁹/.037 and J costs
(8×10⁻⁷+5.2×10⁻⁹)/.021. The two derivatives of the inversion are
bounded by 4 and 1 respectively. T costs below .00004 and the held
comparison below .000003. This assumes the stated preparations and
coherent phase settings. No finite laboratory shot count is claimed.

At independently fixed g=π/4 the joint visit predicts
T=[g sin(w)/w]², w²=g²+(4χ)². On 0≤χ≤.1 this decreases strictly.
All seven registered intervals require .0084<χ<.0101 and exclude the
balanced .5 prediction. The data identify the local detuning magnitude
within that generator family. They do not select the detuning sign.
Different stationary lines are different preparations. A change in
this static susceptibility alone cannot establish a change with probe
scale, an intrinsic charged threshold or an absolute mass.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
python -B -m "$m.fork_price"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_fork_price"
~~~
