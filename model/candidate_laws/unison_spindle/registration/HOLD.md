# Can a charge carry evidence of a turn before it moves?

**Yes for one component of the Spindle hand, under a
common transfer calibration.** Homes 0 and 319 can recover
the turn of the doublet during a report with a vacancy or
double at one home. Giving the transfer itself a free turn
still leaves evidence of the earlier rotation. A detector
that can tell how long the hand waited can imitate the same
phase. The final law has not been found.

A [separate comparison on 288 paired starts](LOCAL_TURN.md)
resolves a triplet turn with a calibration specific to the
wait, the directed contact and the charge.

[Design](DESIGN.md#does-a-charge-carry-evidence-of-a-turn-while-held-at-one-home)
· [Reader](hold.py) · [Test](hold_angle.py) · [Results](hold.json)
· [Checks](test_hold.py)

## 2a · What the receivers use

Use the [two sets of 48 matched L2 settlements](BLIND.md#reproduce).
Repeat separately on the [146 earlier settlements](README.md#which-readings-are-shared)
used for learning the clock on unit loads. Both comparisons
reuse the archives. The charged answers are disjoint from
the unit-load answers. The statistical bounds apply to the
specified readers under the conditional instrument law.

Work through active report 48 or settlement. Compare the
deliveries to 0 and 319. Count each sign once. Start the
hand at its most recent sharp reset or preparation. Keep a
vacancy or double that either moves immediately or stays
at one home for a complete report without firing and then
moves. The latter is a held charge. On the final report the
hand crosses exactly one contact and retains its charge
through the closing measurement. Follow the three local
appointments in order. A meeting of two charges of the
same sign on this path ties the identities. Exclude these
cases. Check every retained path by walking it backwards
from the detector, including all slots before departure
and after arrival.

| Single crossings retaining charge | Matched | Earlier |
|---|---:|---:|
| Candidates | 40,307 | 62,185 |
| More than one idle report | 769 | 1,253 |
| Equal charges on a remaining path | 5,468 | 9,098 |
| Immediate | 30,971 | 47,086 |
| Held | 3,099 | 4,748 |

### Are the held charges visible electrically?

Take the outward sum of electric readings at the sending
home. Add its recorded initial load minus one. Under the
[balance law](../../unison_loom/BALANCE.md) the conditional
mean gives the held charge. Compare the closing of the quiet
report and the mean of the two openings at the next report.
The transfer decision and port pulse use the opening
difference. Its error is independent of the mean under
the equal-variance Gaussian calibration. Use a second
selection with initial load one so the inventory correction
vanishes. The two laws have identical electrical records.

Within each report let \(w\) select the homes of one group,
and let \(D\) take outward sums. Both instruments have
variance \(3\|w^\top D\|^2\) for the group sum. Sum these
variances over reports and preparations, take the square
root and divide by the count. Multiply by the standard
normal quantile at \(1-0.001/16\). The resulting half-widths
cover eight means together at risk 0.001 per panel.

| Held group | Count | Close | Next opening | Half-width |
|---|---:|---:|---:|---:|
| Matched vacancies | 1,507 | −1.036 | −0.971 | 0.297 |
| Matched doubles | 1,592 | 0.851 | 0.973 | 0.289 |
| Matched vacancies at initially neutral homes | 1,031 | −1.093 | −0.965 | 0.359 |
| Matched doubles at initially neutral homes | 1,062 | 0.897 | 0.970 | 0.354 |
| Earlier vacancies | 2,340 | −1.009 | −0.968 | 0.238 |
| Earlier doubles | 2,408 | 1.014 | 0.989 | 0.235 |
| Earlier vacancies at initially neutral homes | 1,573 | −1.008 | −0.986 | 0.291 |
| Earlier doubles at initially neutral homes | 1,647 | 1.006 | 0.902 | 0.284 |

Each mean resolves the sign and admits the recorded unit
charge. An individual electrical reading is much noisier.

## How to separate holding from crossing

Write \(l=0\) for immediate and \(l=1\) for held. Keep the
pulses, exchange, preparation and final analyser fixed at
their recorded calibrations. Split each triplet into the
components fixed and turned by its free rotation. For
turns \(x,y\) on the quiet report and \(b,h\) on the
transfer report, put \(r=e^{-ix},s=e^{-ib}\). The plus
amplitude has the form

\[
 a+Bs+dr+ers+c\exp[-i(h+ly)].
\]

For immediate transfers \(d=e=0\). The [coefficients](hold.py)
come from multiplying the recorded port and link actions
on each of the four triplet branches and the doublet. The
doublet phase commutes with those actions. Applying equal
rates in both reports collapses the triplet polynomial to
coefficients \(a,B+d,e\). A check against the independent
native field step uses that identity.

* To test \(x\), use held signs alone. At a trial \(r\)
  the triplet terms are \(a+dr\) and \((B+er)s\). Give
  \(s\) and the total doublet phase complete freedom.
* To test \(y\), use both kinds of transfer. Absorb
  \(e^{-ily}\) into \(c\). Allow all three remaining
  phases \(r,s,e^{-ih}\) to vary together.

Within each charge and analyser parity allow any distribution
of the unmeasured angles, common across preparations, pulse
settings and both waiting counts. Use independent binary
answers conditional on those settings with the corresponding
marginal probabilities. The tested angle is common within
the stated panel. Repeat with each charge separately.

### Which trial angles can the signs exclude?

Expand the squared modulus, combining equal powers before
projecting. In the high-angle test, for example, the
coefficient of \(s\) inside twice the real part is
\(\bar a B+\bar d e\). Use the [receiving test](BLIND.md#remove-all-the-allowed-rotations-at-once)
on the resulting columns, aiming at the learned pair from
unit-load signs. Each column and the diagonal power have only
constant, sine and cosine terms in the trial angle. Evaluate
them at zero, \(\pi\) and \(\pi/2\) to obtain the three
coefficients. The QR reduction uses these and the forecast
alone. Only the final inner products use answers.

Cover a full turn with 1,024 equal cells. Use one fixed
contrast at each centre. Varying just the trial angle changes
a held probability as a constant plus one sinusoid. Since a
probability stays in \([0,1]\), the amplitude is at most
one half. A departure of at most \(R\) radians therefore
changes a unit contrast by at most \(R\sqrt{n}/2\) for \(n\)
held readings. Add this to the cutoff and numerical allowance.
Only the cell of the true angle needs to survive. The twelve
angle sets per panel cost at most 0.0012 together.

| Panel | Charge | Low angle | High angle |
|---|---|---:|---:|
| Spindle, matched | Both | −0.185 to 1.056 | 0.601 to 1.946 |
| | Vacancy | −0.381 to 1.203 | 0.343 to 2.160 |
| | Double | −0.516 to 1.565 | 0.288 to 2.314 |
| Spindle, earlier | Both | 0.141 to 1.154 | 0.951 to 2.056 |
| | Vacancy | −0.068 to 1.252 | 0.589 to 2.081 |
| | Double | −0.031 to 1.510 | 0.871 to 2.504 |
| Loom, matched | Both | −0.731 to 0.381 | −0.301 to 0.945 |
| Loom, earlier | Both | −0.608 to 0.412 | −0.129 to 0.988 |

The units are radians per quiet report modulo a turn. The
Spindle high-angle exclusion repeats on both signs of charge.
The pooled low-angle exclusion occurs only on the earlier
sample. All Loom sets include zero.

The learned angle always survives its own projection. Check
it separately by comparing the joint likelihood on the held
signs with the equal mixture of the [24 nearby changes](predict.py)
to the quiet angles alone. The transfer angles stay fixed
for this check. Across charges, laws and samples the largest
log advantage for the mixture is below 0.021. Each comparison
would reject above \(\log 1000\) at risk 0.001. The evidence
against a stopped doublet is much stronger when the transfer
angles are fixed. On matched Spindle the fixed comparison
gives log 458.80. Even on matched Loom it gives log 90.43.

## 2b · What could imitate a held turn?

Changing \(y\) by \(\delta\) while changing \(h\) by
\(-l\delta\) leaves every sign probability identical. An
analyser that remembers the wait can therefore imitate any
held doublet turn. Sharing the transfer calibration between
the two waiting counts is essential.

In a [synthetic control](test_hold.py) add 1.1 radians to
the held doublet alone, starting at angles 0.52 and 1.37.
For 90 repetitions of the L2-7093 settings with new binary
draws, only 36 distinct held settings contribute. The projection
leaves zero possible even when aimed at the changed
phase. The separate likelihood check rejects the old forecast.
On all matched settings the correctly aimed projection
scores 6.59 against zero and 3.89 against 1.37. The earlier
settings give 7.78 and 4.39. All four exceed 2.146. These
are checks of the detector using synthetic answers.

A held charge has a fixed reporting address for one report.
The records supply no test of rest in three reconstructed
spatial directions. Both signs admit the ordinary hand
angles. These measurements leave open an independent clock
for proper duration, an identified species and its rest mass.

## Replay

Follow the [reference preparation](README.md#reproduce)
and the [two standalone preparations](BLIND.md#reproduce)
for the kernels, bookings, manifests and SHA-256 digests.
From the repository root run

~~~sh
p=model.candidate_laws.unison_spindle.registration
python -B -m "$p.hold_angle" temp/validation temp/receivers temp/native
python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_spindle/registration/test_hold.py
~~~

Compare the parsed deposit with numerical tolerance for
the linear algebra. The signs in the shifted control are
generated separately from the archive measurements.
