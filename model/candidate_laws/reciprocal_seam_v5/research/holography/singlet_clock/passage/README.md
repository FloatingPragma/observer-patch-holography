# Can another station read the charge signal after a free release?

**2a · It reads a phase difference.** At home 1597151114 change
only the phase of a negative reply. Remove the instrument. Twenty
release records later, home 1597151117 can tell the difference in
its own charge counts. It cannot tell four records earlier.
The route bends out of a plane in all 28 World displays. The two
stations have no homes in common.

The later response survives two initial layouts at each of two
electric settings. The nearest receiver and a single calibration
launch protocol predict the other eight receivers. Keeping a
record of the departure sign eliminates the phase response.
The test distinguishes the specified alternatives on a prepared
guide. The [first whole arrival](ARRIVAL.md) gives poor evidence
for an intact travelling clock. Identifying a stable species and
calibrating its proper time remain open.

[First question](LEADING_PLAN.md) · [Second question](SECOND_PLAN.md)
· [Station selection and guided comparison](GUIDED.md)
· [Whole arrivals](ARRIVAL.md)

**A stronger comparison.** The [two-home phase test](PAIR.md)
excludes measurement followed by preparation on the specified
interface. The two leading charges carry a phase that tracks
their separation. One affine rate per release record fails
on the three stops without a stay correction.

## Who compares which records?

Use release 20261216-recorded-seam-v5, job 20261216-v5-r13952-02,
Level 202, seed 2026120202, shot 0. The [run manifest](../../../../cloud/receipts/level202-r13952/manifest.json)
has SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The archive supplies the contacts, priorities and opening reports.
Everything after preparation is a simulated continuation using the
[Collider release](../collider.mjs) at
`bdc6d678ede93b2f9f143dc8f764bf515510fa3f`.
We compose its columns in OPH. The [source checks](../REPLAY.md)
and [additional columns](neutral.json) include a neutral upper.
The counts below are grouped simulated draws. No claim about the
natural prevalence of the preparations follows.

Add 1,597,150,000 to the following names. Number seats from zero.

| Station | Seats, in order |
|---|---|
| Sender | 1109 1154 1166 1167 1165 1162 1163 1161 1114 |
| Receiver | 1115 1113 790 796 785 1106 1118 1119 1117 |

On fresh copies use the [local preparation](../PREPARE.md)
unchanged on the sender with its own four sets. Six positives
and three lowers have total charge −3 in thirds. The nine
receiving homes each start with a neutral upper. With offset
$o=0,1$, the outward field at each cut is $o$ plus the sum of
charges to its left. Supply equal primary loads. Park other
exchanges, including shortcuts. Each shot uses a new preparation.

Count sender lists after the final preparation reply. Use delays
0 through 6, 29, 101 and 1,000,003. After this delay, release the
whole enrolled path. On each copy every home counts its own
release records including waits. The [rule](../../../../SPEC.md#release-and-detection)
matches equal counts from release. The four successive sets
of live contacts, each named by its left seat, are

    0 4 9 13     |     1 3 5 8 10 12 14     |     2 6 11 15     |     7 16

Every link pays its price every count. The first possible charge
reply on the nine right homes occurs respectively at

    2 5 6 7 10 13 14 15 16.

These are readings relative to release. This experiment supplies
neither elapsed seconds nor a common cosmic time. No question
interrupts the release. A terminal question reads negative,
positive or neutral. Different stops use different copies.

## How a single home can see the source period

[Calculation](leading.py) · [Counts](leading.json) · [Tests](test_leading.py)

In the first question at each home only seat 8 of the sender
can contribute. Work backwards one set at a time, adding both
ends of every active contact meeting the current set of possible
influences. This reaches 8 before its first exchange with 7.
The electric field of each included link is fixed from the
right boundary and the charges to its right. A spectator phase
on an excluded link cancels from the terminal probability.
In particular the field on the cut left of 8 stays unchanged
by any exchange to its right. The ten-site restriction therefore
includes all the paths needed for this question.

At first arrival a charge has to take every forward opportunity.
Missing one loses four counts on that contact. On this path the
outgoing field before each exchange is $E=o-3$. If the arriving
charge is $q$ in thirds, the cut changes to $E-q$. Exponentiating
the two alternatives for one comparison gives

$$
 d_q=\frac{E^2-(E-q)^2}{216},\qquad
 w_q=\sqrt{(\pi/4)^2+d_q^2},\qquad
 p_q=\left(\frac{\pi\sin w_q}{4w_q}\right)^2 .
$$

At receiver $j$, numbered 1 to 9, the probability for sign $q$
is the sender's departure probability times $p_q^j$. The
factor at 1117 lies between .00194 and .00196. Sharp starts
with lowers at 0,1,8 or 0,1,2 calibrate the two alternatives.
The first receiver gives $p_q$ directly. Its powers and the
sender's counts predict every signed rate on the other eight.
Reversing the signs fails. Cutting any required crossing
removes the first signal. A separate [OPH sector](../../../../base/release.py)
gives the same full distribution through count 16.

Ask 1117 at **fixed** count 16 while varying the source delay
over 256 consecutive lists starting at zero and again at
1,000,003. Divide the negative rate by the measured efficiency.
The [frequency fit](../after.py) knows no reference angle.
The eight fits differ from the respective source frequencies
.797618072 and .867260101 by less than .00013 radians per
sender list. These are point estimates. The entire law of this
first reading is unchanged if the sender records its sign
before flight. The receiver can read a varying source with
no clock of its own running at that frequency.

## How the second question detects a difference

[Release](phase.py) · [Counts](phase.json) · [Prediction](forecast.py)
· [Independent calculation](audit.py) · [Tests](test_phase.py)

On seat 8 apply $e^{i\phi}$ only to the lower alternative at
departure. Take $\phi=0,\pi/2,\pi,3\pi/2$. This extra instrument
changes no initial charge probability. At each receiver ask four
counts after its first possible arrival. Call the negative rate
$r_j(\phi)$. Compare the two pairs of opposite settings by

$$
 Z_j=r_j(0)-r_j(\pi)-i[r_j(\pi/2)-r_j(3\pi/2)].
$$

At 1117 the observed $|Z_9|$ ranges from .004889 to .005085
at offset zero and from .002956 to .007910 at offset one.
The magnitude combines both quadratures. It is the fitted
peak-to-peak change under rotation. A retained sign at
departure and the same four settings give magnitudes below
.000069 throughout the panel.

**Why two charged seats suffice.** Before the second possible
intervention of the bridge, the relevant sender gates on
contacts 0 through 6 are those in the first three sets.
Contact 7 exchanges only at count 4. The earlier exchanges to
its left commute with all the earlier ones to its right.
An exchange changes just its own cut. Thus the price of link
7 for those three counts can be assigned entirely to the right
calculation. After count 4 the next contact across 7 comes at
8, too late to cross 8 at 6. The third chance to cross 8
comes at 10 and misses all nine second questions.

Apply the three left sets, retain seats 7 and 8 and trace over
the other seven names. For each unordered pair on these two
seats, continue on 7 through 17 with the original contact times.
The external field for that calculation is fixed by the sum of
the two charges. Terminal charge effects preserve the multiset
of names. Different unordered pairs therefore contribute
incoherently. Only the two orders of a lower and a positive
can give a term depending on $\phi$. All three positive names
give the same matrix element $H_j$ of the terminal negative
effect, by exchange symmetry. If $\beta$ sums the matching
off-diagonal products from the sender, the varying part of
$r_j$ is $2\operatorname{Re}(e^{i\phi}\beta H_j)$. Consequently

$$
 Z_j=4\beta H_j.
$$

The [independent calculation](audit.py) takes the larger
backward region, seats 4 through 17. On a check family with
three lowers and two equal positives there, it propagates
20,020 ordinary words with the Collider columns. For every
receiver and all three outcomes, every matrix entry between
the ten initial layouts agrees with the reduced calculation
to $10^{-11}$. This includes the cross terms between layouts.

**Prediction from counts.** At each offset take the first
layout at delay zero as calibration $A$. For each of the
other nineteen preparations $B$ give the reader only $Z_1(B)$.
It predicts $Z_j(B)$ by multiplying by $Z_j(A)/Z_1(A)$.
No simulator label, hidden phase or later reading enters this
inverse. The largest error at 1117 is below .000025. All 304
complex predictions on the eight withheld receivers pass the
simultaneous comparison. If a copy of the sign is retained
and ignored, $\beta=0$. Even the reference contrast fails to
resolve. The test excludes that copying mechanism. It allows
other mechanisms with the same phase response.

## Resolution and scope

Each question uses $2^{29}$ accepted preparations. Transit
failures count in the denominator. The files give raw attempt
totals including failed preparations, drawn by a negative
binomial law using the success rate rounded to eleven decimal
places. First-question attempts exclude the sharp calibration
copies. The three-way trial rounds the first two probabilities
to $10^{-9}$ and assigns the remainder to neutral. These
grouped trials can represent over $10^{17}$ attempts per
layout. They use calculated probabilities, without executing
a history for each draw.

For the short first-arrival comparisons use the [test](test_leading.py)
bound $\sqrt{\log(2048/.01)/(2N)}+10^{-9}$ per rate, with
$N=2^{29}$. Propagate the uncertainty in a measured efficiency
through its $j$th power using $j(.5+h)^{j-1}h$ for half width
$h$. For the second question use
$h=\sqrt{\log(5760/.01)/(2N)}+10^{-9}$ on the 2,880 negative
rates. Each family has 99% simultaneous sampling coverage by
Hoeffding's inequality. Opposite pairs give a disk of radius
$R=2\sqrt2 h<.000315$ about each complex contrast. For observed
ratio $a=Z_j(A)/Z_1(A)$ the ratio error is at most
$R(1+|a|)/(|Z_1(A)|-R)$. Multiply that by $|Z_1(B)|+R$ and
add $R(1+|a|)$ for the two readings on B. The resulting limit
at 1117 is below .00078. These are sampling allowances for the
simulated probabilities. The prefix and sector calculations
assume the [preparation tolerances](../PREPARE.md) and ideal
control settings. They do not model instrument drift.

## Replay

The [sampler](sampling.py) separates calculated input
probabilities from the counts. Fresh runs record the rates
used for drawing. The replay checks every such rate against
a fresh calculation, with an absolute allowance of
$5\times10^{-8}$ plus .51 unit of the stored rounding grid.
It then repeats the seeded draws at the recorded probabilities
and requires exact agreement of the counts. This distinction
matters for long powers. A few parts in a billion can change
the last digits of the integer counts on another platform.
The [guided](GUIDED.md) arrival and failure probabilities
are calculated outputs, checked separately to $10^{-8}$.
None of the date or phase readers receives the input tables.

From the repository root set the module name below in a shell.
The transfer command reads the pinned Collider checkout.
The other commands use the stored columns.

```sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.singlet_clock.passage
export OPH_LDC_ROOT=/path/to/large-defect-collider
python -m "$m.transfer"
python -m "$m.leading"
python -m "$m.phase"
python -m "$m.forecast"
python -m "$m.experiment"
python -m "$m.reader"
python -m pytest -q model/candidate_laws/reciprocal_seam_v5/research/holography/singlet_clock/passage
```
