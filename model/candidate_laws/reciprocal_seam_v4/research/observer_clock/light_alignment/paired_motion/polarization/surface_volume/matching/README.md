# Can a single paid partner on each surface give a stable 3D charge?

**Yes in this regular free construction.** The charged line
survives with a finite gap and a common speed in all three
directions while every electric square keeps its original price.
Two simulated observers infer .02774849 to .02775122 radians per
comparison interval at rest with 64 matched counts per interval.
The large-scale limit is about .027749. The same number of
paid pairs in a plane fails the reserved readings.

[Plan](PLAN.md) · [Prediction before the detector](PREDICTION.md) ·
[Continuum proof](THEORY.md) · [Finite reader](detector.py) ·
[Controls](test_matching.py) · [Scalar proofs](Matching.lean)

## 1 · What is supplied?

Use the regular ordered extension of the two surface lists
in the [paired survey](../README.md). Take L a positive
integer, n = L³, with n matched counts per comparison interval.
In each period a mark (h,l) on the first list has one paying
partner (h,r) on the second, given by

    r = l + L(h + L l)   modulo n.

All other partners remain possible positions of the charge.
The [inverse](THEORY.md) gives one paying partner in the other
direction as well. This supplies one split terminal for each
surface mark, distributing n² of them over n³ paired positions.
L is a design variable for refinement. It has no established
correspondence with a sphere level. The rule is a hypothesis
about which records are paired, independently testable by
local signed work on the two rails at the listed addresses.

Use the [balanced fork](../../fixed_fork/README.md) with the
original 15 trunk links at every division. For a paid pair
the empty readings on A and B are −2 and −1 in thirds.
Delivering a lower shifts the occupied reading by three.
The signed prices are −3χ and +3χ for electric coefficient
χ per square. At all other pairs use two successive readings
(−2,−1) on A and (−1,−2) on B as on the fork's reference
arms. The same shift on both links now costs zero on either
rail. Every preset and all compensating fields are supplied.
Zero net price does not mean zero field.

Define the new free law directly on paired positions, tags
and rails. The holding term at zero transfer cancels the
occupation dependence of the trunk on all four words. The
test checks this on the full six-word fork including its
source. Add the separate neutral hopping matrix of
[the complete star](../LIMIT.md) at every position. Lift
this quadratic generator with the occupied ordering and fill
the negative modes. One lower costs one unit of negative
charge, offset by the store. A vacancy has the opposite sign.
Restoring the original electric prices in this construction
does not establish the hopping, store subtraction, preparation
or timing on native v4. In particular a chain of isolated
fork transfers has not been proved to implement this entire
position-space generator.

## 2a · What do two homes read?

Observer 0 at 1597151118 uses the optical chart. Home 1597151106
uses signed arrivals. Both use the complete neighbourhood of
Level 202, radius 3000, seed 2026120202, shot zero, release
`20261203-electric-seams-v1`, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
They compare the 0 to 1631 length, release, choice of tag,
coherent rail settings, storage phase and stop by their matched
local counts. These are simulated follow-ups using two readers
of the same registration. No such charge trial is in the archive.

For each launch, add against a parked store on the first tag,
uniform on the 64 residues of the matching difference. Use
B alone or the symmetric normalized A+B. In motion use
k = (1,−2,2)/16 in the recovered frame. Compare the real and
imaginary returns on separate copies at 46 intervals. For
empty-band projector P and interval generator H the amplitude
is ⟨v|P exp(−i46H)|v⟩. This follows by expanding the added
orbital v on the filled reference. Occupied terms vanish and
the common filled phase cancels. Retain every failed load.
The two + frequencies are (1+Re)/2 and (1+Im)/2 with the
second comparator oriented for the imaginary part.

The [frozen calculation](https://github.com/FloatingPragma/observer-patch-holography/commit/fb81a577047168a44fd5e77beded8e8764a52a58)
uses the neutral shifts and the [AB and BK calibration](../frames/CLOCKS.md).
The charge detector separately constructs the generator from
the integer transfers and two surface moves, sums every
positive mode and samples the comparisons. The table shows
the largest absolute component difference over both homes
at each launch. Each control uses the same detector.

| Placement | Rest B | Rest A+B | Moving B | Moving A+B |
| --- | ---: | ---: | ---: | ---: |
| Predicted matching | .00000125 | .00000059 | .00000273 | .00000044 |
| Flat r = l | .001532 | .004536 | .001541 | .003538 |
| All sites at mean price | .001079 | .020831 | .000867 | .015254 |
| All sites at full price | .86029 | .45141 | 1.18899 | .61484 |
| Allowed | .00054 | .00054 | .00050 | .00050 |

The mean price control is the [earlier refinement](../LIMIT.md).
It agrees in the average diagonal cost and fails even on B
alone. Mixing between the waves gives an extra coherent A+B
response. The flat control changes just the matching. None
of these comparisons selects the actual microscopic pairing.

### Recovering the line without its predicted value

The [reader](detector.py) uses the B counts, neutral frequencies,
the pairing hypothesis and the coarse range 0 < m ≤ .035
from the local electric calibration. It never uses the forecast
centre or the price recovered by the detailed beat fit.
For the [folded neutral frequencies](THEORY.md) write

    b = .065,    S = Σⱼ≠₀ 1/(n sⱼ − b)²,    U = 1/(1/.035 − b S).

All denominators are positive. On [−b,b], ‖G′‖ ≤ S and
|a| ≤ b S in the notation of the proof. Thus ‖T‖ ≤ U.
Both tests give n s₀ + U < b. This ensures both low crossings.
The combined weight outside them is at most S U² < .000061
by the normalization formula. Also 46 b < π. Let z be the two
observed B components combined into one complex return. If ε
bounds the counting and numerical error in the complex plane,
the positive energy lies in

    (−arg z ± arcsin((S U² + ε)/|z|))/46.

This is the tangent bound on the disk containing the low
amplitude. The code rejects an unresolved angle or modulus.

| Home | Rest energy | Moving energy |
| --- | ---: | ---: |
| 1597151118 | .02774850–.02775122 | .03914549–.03914867 |
| 1597151106 | .02774849–.02775122 | .03914548–.03914867 |

The intervals condition on the stated neutral and contact
model. They refer to angular energy in the observer comparison,
with no assigned conversion to seconds or electronvolts.

### Forecast allowance

The detailed forecast uses the midpoint of the two-contact
price interval. A price radius d changes the interval generator
by at most D = n d. Write g for the smaller absolute low
frequency at the midpoint. It is the gap about zero by
the reduction, and D < g. Duhamel's formula bounds the
propagator difference by 46 D. The positive projector changes
by at most D/(2(g−D)). Indeed integrate the resolvent difference
along the imaginary axis. Both resolvent norms at iy are
at most 1/√((g−D)²+y²), so integration with factor 1/(2π)
gives the bound. Add the exact omitted weight at the midpoint
and the amplitude error ε. The [forecast](forecast.py) rounds
these bounds out for both readers.

## 2b · What distinguishes three spatial directions?

For each fixed physical pitch k the [proof](THEORY.md) gives
a limiting free line with squared frequency M² + c²|k|².
Here c is the independently measured neutral slope and M
depends on all the neutral modes and the electric price.
The estimate of M from a bounded polynomial quadrature lies
between .02774856 and .02774911 for the ideal coefficient.
At every tested pitch the free charged line lies below the
energy of a charge plus an additional pair. The analytic
separation holds independently of the quadrature precision.

| L | Counts per interval | Rest | Mixed | Rest weight outside both low lines |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | .027777778 | .039202897 | 0 |
| 4 | 64 | .027749872 | .039147119 | .00003787 |
| 16 | 4096 | .027749079 | .039146075 | .00000079 |
| 48 | 110592 | .027749072 | .039146066 | .000000031 |

At L = 48 the axial frequencies at magnitude 1/16 agree
within 10⁻⁹. Flat placement leaves a spread above .000004
and over .00073 of the rest weight outside the two lines.
The finite result on a flat matching does not exclude other
stable responses there.

Bernhard's [patch transfer](../../../../../../patch_transfer/README.md)
resolves three material directions in another comparison.
The [field clock](../../../../../../../openwave/row_27/field_clock.md)
constrains the two returned source preparations. Neither
measurement supplies the residue matching, physical clock
ratio or selection of the regular extension here. The two
surface lists encode the one-charge address with joint
operations. The [capacity bound](../RULER.md) still applies
to a full many-body memory. This calculation assumes a free
occupied reference and leaves its surface implementation open.
It establishes neither radiative stability nor identification
of an electron by independent charge, spin, exchange and weak
readings. The [native assessment](../../../../../../../SCORECARD.md)
is unchanged.

## Can the registered aperture supply the matching?

**The exact one-to-one assignment fails on the registered
lists.** At fixed h take only the actual pairs and require
one partner per visible endpoint. There are 589 left and
588 right names. Both reconstructions admit at most 563
disjoint pairs, leaving 26 left and 25 right names unmatched.
This upper bound is the sum of the smaller column sizes.
The [calculation](aperture.py) attains it separately in every
column. The discrepancy is larger than a single missing name
because partners cannot change h.

Can repeated preparations realize equal frequencies within
each list conditional on h? With a left and b right names
grant K = lcm(a,b) bookings, K/a per left name and K/b per
right name. Match these requested copies only along registered
pairs. This works exactly in 28 of 29 columns. The
[independent signed reconstruction](../metric.py) identifies
the exception at h = 3 relative to report 0, absolute h = 4.

* There are 22 left names, 24 right names and K = 264.
  Left 1597150939 appears only in report 20042, paired with
  right 1597150239. Thus the right probability must be at
  least the left one. The uniform targets are 11/264 and
  12/264 respectively. This excludes simultaneous uniformity
  for **any** repeated schedule on that support.
* If both list distributions must be within total variation
  ε of uniform, each singleton error is at most ε. Hence
  2ε ≥ 1/264. The calculation attains ε = 1/528.
  Match 263 slots, then satisfy the remaining left slot with
  an allowed right partner in one schedule. Satisfy the
  remaining right slot with an allowed left partner in the
  other. Pool the schedules equally. Report 20042 now occurs
  23 times out of 528. The test checks the full list of
  report multiplicities against both sets of signed names.

These are bounds on selecting bookings with replacement.
Unselected reports remain in the aperture. Neither the
schedule nor the obstruction identifies paid terminals in
the archive. Extra partners beyond the aperture, a different
choice of joint reader or unequal endpoint frequencies change
the problem. This is the missing link between the regular
continuum proof and these finite records.

## Precision and replay

From the repository root with the [test environment](../../../../../../../../../requirements-tests.txt)

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 SYMPY_GROUND_TYPES=python
m=model.candidate_laws.reciprocal_seam_v4.research.observer_clock.light_alignment.paired_motion.polarization.surface_volume.matching
for experiment in forecast detector limit aperture
do
  python -B -W error -m "$m.$experiment" || exit 1
done
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m"
~~~

The contacts use the 32 frequencies of stream 29. The held
detector uses 64 more on stream 30. Each seed includes
2026120202 and the home. Use 2⁴⁴ simulated trials per frequency,
Hoeffding risk .000002 each, combined risk below .0002 and a
2 × 10⁻⁸ numerical allowance per frequency. Use ε equal to
2√2 times the resulting frequency radius plus 2 × 10⁻⁸.
This covers counting conditional on the supplied apparatus.
Numerical allowances are checked by independent formulations.
They are not formal floating-point certificates. The tests
include a complete 512-address calculation on two surfaces,
full spectra and spectral weights through L = 4, adversarial
readings and the fixed forecast windows. Lean checks the
linked scalar identities.
