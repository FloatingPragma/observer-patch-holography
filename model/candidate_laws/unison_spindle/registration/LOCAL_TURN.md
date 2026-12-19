# Can a detector that remembers the wait imitate both turns?

**The triplet leaves evidence of a turn before the charge
moves.** On 9,007 held charges in Unison Spindle, receivers
0 and 319 can reject stopping even if each directed contact
has its own calibration for each sign of charge. The
vacancies alone pass this test. The doubles resolve a turn
with a calibration per destination and charge. The matched
Loom signs leave stopping possible. The final law has not
been found.

**Calibration has a measurable cost.** With a new pair of
angles at every measurement, a stopped competitor reproduces
8,687 of the 9,007 nominal plus probabilities exactly.
Even an ideal test on these held signs with false positive
risk 0.001 then has at most 6.63% power against the nominal
Spindle turn.

[Design](DESIGN.md#can-a-detector-that-remembers-the-wait-imitate-both-turns)
· [Reader](local_turn.py) · [Results](local_turn.json)
· [Stopped competitor](stopped.py) · [Power bound](Power.lean)
· [Checks](test_local_turn.py)

## 2a · What reaches the two homes

At settlement each receiver can verify the same histories.
Count both deliveries of each answer once. Follow the
[held path](HOLD.md#2a--what-the-receivers-use) from reset
or preparation. The hand stays at the sending home for
one quiet report. It crosses one contact on the next report
and the arriving home records a binary sign. Keep a vacancy
or double with no equal-charge meeting during either report.
Verify each path backwards through all local appointments.

Use the first 48 active reports or stop at settlement. Across
288 new L2 starts, 115,561 single crossings keep their charge.
Remove 2,277 longer waits and then 16,269 tied paths. Of
the remainder, 88,008 leave immediately. The test uses only
the 4,438 held vacancies and 4,569 held doubles. Immediate
transfers place **no** constraint on a detector that remembers
the wait. Both laws see the same settings. Their hand signs
can differ. Pooling starts tests a common instrument.

### What changes in the detector

Keep the recorded pulses, transfer matrix, reset and
analyser. For a quiet triplet angle \(x\), put \(r=e^{-ix}\).
Let \(s\) be the free triplet phase on the crossing report
and \(h\) the free total doublet phase. The measured plus
probability is

\[
 \mu_i=|A_i+B_i s+c_i h|^2,\qquad
 A_i=a_i+d_i r,\quad B_i=b_i+e_i r.
\]

The [five amplitudes](hold.py) use the settings of that
specific path. The earlier doublet turn commutes with the
pulses and disappears into \(h\). The triplet turn acts
before the quiet pulses. It changes the magnitudes entering
the later interference.

Allow an arbitrary joint distribution of \(s,h\) within each
group, common across its recorded settings and starts. Assume
independent binary answers conditional on the settings, with
the corresponding marginal probabilities. The three tests
group by directed contact and charge, destination and charge,
or just one sign each. They use the same [unit-load forecast](BLIND.md#forecasts-recorded-before-the-fresh-run)
for both laws, with angles 0.52229 and 1.37045 radians
rounded here. The risk statements concern this conditional
instrument. Each fixed simulation seed gives a reproducible
record.

### What the signs exclude

The table gives lower bounds on log evidence against a
stopped triplet. Use the cutoff \(\log(18/0.001)=9.79813\)
rounded up. The risk of any false rejection across the
18 tests is at most 0.001. The last column gives a radius
around zero in radians excluded for a common quiet turn,
modulo a full turn. A dash leaves stopping possible.

| Calibration | Charge | Groups | Spindle | Loom | Spindle radius |
|---|---|---:|---:|---:|---:|
| Directed contact | Both | 1,908 | 20.53 | −72.48 | 0.16 |
| | Vacancy | 955 | 13.35 | −37.92 | 0.09 |
| | Double | 953 | 7.18 | −34.56 | — |
| Destination | Both | 640 | 34.27 | −99.78 | 0.21 |
| | Vacancy | 320 | 18.62 | −52.43 | 0.13 |
| | Double | 320 | 15.65 | −47.34 | 0.12 |
| Individual | Both | 9,007 | 2.51 | −4.75 | — |
| | Vacancy | 4,438 | 1.75 | −2.90 | — |
| | Double | 4,569 | 0.76 | −1.85 | — |

The learned quiet turn survives every comparison. The
contrast was designed to separate stopping. Survival gives
no precise estimate of the rate. With the directed contact
calibration, the pooled exclusion of stopping survives even
if six signs have entirely arbitrary plus probabilities.
With destination calibration it survives eleven. The records
do not establish that every hand turns.

## How to cover all detector angles

Let \(p_i\) be the frozen forecast. Choose an interior
reference probability \(q_i\) using only settings.
For an observed plus use \(p_i/q_i\), for a minus use
\((1-p_i)/(1-q_i)\). Call their product \(L\). With
\(w_i=(p_i-q_i)/(q_i(1-q_i))\), independence gives

\[
 \log \mathbb E_\mu L
 =\sum_i\log(1+w_i(\mu_i-q_i))
 \le \sum_i w_i(\mu_i-q_i).
\]

For each group expand the right side. The constant part is
the weighted sum of \(|A|^2+|B|^2+|c|^2-q\). The three
complex coefficients \(U,V,W\) are the weighted sums of
\(2\bar A B,2\bar A c,2\bar B c\). The remaining maximum is

\[
 \max_{|s|=1}\big[\Re(Us)+|V+W\bar s|\big].
\]

This maximizes over \(h\) exactly. Averaging over any joint
distribution cannot raise the maximum. Use 192 evenly spaced
phases. Hold the true maximizing \(h\) fixed on the way to
the nearest grid point. The first derivative vanishes at the
maximum and the absolute second derivative is at most
\(|U|+|W|\). Add \((|U|+|W|)(\pi/192)^2/2\) per group.
For an individual sign use the triangle interval below.

Subtract this upper bound, including the constant part,
from \(\log L\). Allow an extra \(10^{-6}\) in each
probability, costing \(10^{-6}\sum|w_i|\), and a further
\(10^{-6}\) in the score. Markov's inequality gives the
cutoff above. For \(k\) arbitrary responses subtract the
\(k\) largest \(|w_i|\) as well. For any fixed detector
phases each probability is a constant plus one sinusoid in
\(x\), of amplitude at most one half. Between adjacent
endpoints 0.01 radians apart add \(0.01^2\sum|w_i|/16\)
to the larger penalty by linear interpolation. The same
product covers all trial angles. Only the true means need
to pass the inequality.

The [algorithm](local_turn.py) starts at the diagonal power
and takes 96 conditional gradient steps toward a stopped
forecast close to \(p\) in Bernoulli relative entropy.
It chooses the direction on a 96-point grid and bisects
the step 16 times. Keep the iterate with the best bound
on expected log evidence under \(p\) in each group.
Clip both reference and forecast into
\([10^{-8},1-10^{-8}]\). The final bound applies for any
such choice. Convergence of the optimizer affects power.

### Independent check of the full angle family

The [direct reader](replay.py) uses the opposite endpoint's
words, the native field update and the eigensystem of the
hand generator. Run the quiet, crossing and total doublet
phases at rates 3, 1 and 9 along one test circle. Give
the doublet \(9/4\) on a firing report and three times
that on the quiet one. The amplitude frequencies are
0, 1, 3, 4 and 9. The eight distinct nonzero exponent
differences up to sign map to 1, 2, 3, 4, 5, 6, 8 and 9.
Thus 19 equally spaced readings separate **all** terms
of the three-angle probability polynomial. Sum the
absolute Fourier errors to cover arbitrary phase triples.
The largest numerical bound on these settings is below
\(1.63\,10^{-10}\).

## Which improvement would need another instrument?

With individual phases the three lengths \(|A|,|B|,|c|\)
give every resultant length between
\(\max(0,2\max(|A|,|B|,|c|)-S)\) and their sum \(S\).
At \(x=0\) project each target probability onto the squared
interval. The [construction](stopped.py) finds both final
angles by closing two triangles and checks the probability.
Denote the stopped product distribution by \(Q\), with plus
probabilities \(q_i\), and the active target by \(P\).

For any rejection rule \(f\) valued in \([0,1]\), Cauchy–Schwarz
gives

\[
 (\mathbb E_P f)^2\le\mathbb E_Q f\,
 \prod_i\left(1+\frac{(p_i-q_i)^2}{q_i(1-q_i)}\right).
\]

The product is the second moment of the likelihood ratio
under \(Q\). [Lean](Power.lean) checks the finite inequality
for rational inputs by induction over the binary reports.
The triangle calculation and numerical evaluation are separate.
For the nominal Spindle turns the log product is 1.47917
rounded up. At size 0.001 the power is at most 0.0663.
For the unit-load forecast the log product is 1.47022
rounded up and the bound is 0.0660. This limit applies to
these signs conditional on their settings. A second reading
constraining either final phase would change the experiment.

## 2b · What this clock measures

The evidence distinguishes a turn during a local wait from
rotations confined to a later exchange under the stated
repeatability. The pulse and hand operations belong to the
declared law. These readings leave whole turns, the duration
on an independent clock, stable species identity and rest
energy open. No cosmic origin or de Sitter conversion enters.

## Replay

The design is at `645074c1e` and the test at `0453fe51b`.
Use the clean standalone Collider revision
`5e1371f8276a9b01989c3dbc855c178da660f31d` in the
[Windows environment](BLIND.md#reproduce). The L2 seeds run
from 642093 to 929093 by thousands. The two manifest SHA-256
digests and the earlier calibration digest are as follows.

* Spindle `f1629392635242a54cc9540e3b665259f0e888083e8e4dec0a15c83d841a8b77`
* Loom `65fdacd37855d5394fa4811c211addc45134858055ff6d8dcca85a0f37909052`
* Calibration `d0a48ef63ed2ce49d41f311232a2b9c1ce58aed65ebd75d464e6ebb0d2ea2ff6`

~~~sh
p=model.candidate_laws.unison_spindle.registration
python -B -m "$p.local_turn" temp/held --generate "$STANDALONE"
python -B -m "$p.local_turn" temp/held
python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_spindle/registration/test_local_turn.py
~~~
