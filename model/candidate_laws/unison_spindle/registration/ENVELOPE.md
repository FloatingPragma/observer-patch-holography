# Can a receiver imitate a transported clock?

**Homes 0 and 319 recover charged signs that challenge both fine
receiver calibrations on Unison Spindle and matched Unison Loom.**
On 48 separately booked L2 settlements per law, even allowing a
different pair of angles for each wait and receiving home misses
the readings. The result requires the calibrated analyser, reset,
port operations, transfers and recorded triplet path. The final law
has not been found.

[Plan](ENVELOPE_PLAN.md) · [Retrospective pilot](envelope_pilot.json)
· [Replication freeze](ENVELOPE_FREEZE.md) · [Replication](envelope_replication.json)
· [Replay](#replay)

## 2a · Observer measurements

Read every exchanged hand retaining a vacancy or double through local
report 48 or settlement. Use a plus indicator for the analyser answer.
Pool settings across settlements, keeping separate groups for each
combination within one law. The [training fit](learned.json) uses the
169,040 unit-load arrivals per law in the [earlier calibration](BLIND.md).
Use the constant pair of angles. Count reports since the incoming
hand's reset to predict each reading. The reverse check predicts from
the wait at the receiving home instead.

* **Wait** groups by receiving wait.
* **Apparatus** adds charge, number of crossings and receiver parity.
* **Report** adds the local report label to apparatus.
* **Home** uses just receiving wait and exact receiver.
* **Reverse** uses incoming age, charge, crossings and parity.

Report and home are separate, overlapping alternatives. Neither
partition refines the other. The count column gives groups. Old and
fitted margins are lower bounds on expected separation along the
projection and the mixture residual, using the same continuous support.
The linear score uses the original leakage allowance. Replacing just
that allowance with the support changes the score by less than 1e-10
on both panels. The fitted interval shows the score for the mixture
residual, including when that direction loses. Only the choice column
determines which direction enters a replication decision.

### Replication

The [48 bookings](envelope_booking.json) give **32,829 signs per law**.
No replacements, retries or missing pairs. The decision threshold is
about 2.14596703 including the numerical guard. RMS floor gives the
conditional lower bound on root mean square probability error.
Intervals and floors round outward. The Spindle reverse decision uses
the old direction with score in [−0.13959, −0.13958].

| Law | Group | Count | Linear score | Old margin | Fitted margin | Fitted score interval | Choice | Decision | RMS floor |
|---|---|---:|---:|---:|---:|---:|---|---|---:|
| Spindle | wait | 48 | 7.86802 | 8.0015 | 11.2517 | [11.5642, 11.5648] | fit | reject | 0.05198 |
| Spindle | apparatus | 818 | 6.34523 | 6.1770 | 10.1919 | [10.8051, 10.8055] | fit | reject | 0.04779 |
| Spindle | report | 8386 | 2.69480 | 2.3425 | 6.5258 | [6.7377, 6.7379] | fit | reject | 0.02534 |
| Spindle | home | 6891 | 0.47840 | 1.2278 | 6.4347 | [6.6265, 6.6268] | fit | reject | 0.02472 |
| Spindle | reverse | 100 | -0.13959 | 31.9900 | 31.8968 | [-0.2326, -0.2322] | old | open | 0.00000 |
| Loom | wait | 48 | 3.88225 | 3.3617 | 5.2240 | [5.3637, 5.3643] | fit | reject | 0.01775 |
| Loom | apparatus | 818 | 2.86899 | 2.5544 | 4.6791 | [4.8032, 4.8036] | fit | reject | 0.01466 |
| Loom | report | 8386 | 1.00196 | 0.9635 | 3.0244 | [3.2081, 3.2083] | fit | reject | 0.00586 |
| Loom | home | 6891 | 1.16059 | 0.4897 | 3.0079 | [3.4991, 3.4993] | fit | reject | 0.00746 |
| Loom | reverse | 100 | -0.02243 | 29.2202 | 29.2428 | [-0.0723, -0.0718] | fit | open | 0.00000 |

Both reverse tests leave the incoming calibration open. The reverse
margin describes separation **if the wait forecast were true**.
It does not predict a positive score on transported signs.
The Loom result limits any interpretation specific to Spindle.
These tests do not compare the laws against each other.

### Historical pilot

The [public receiver panel](receiver.json) has 32,208 signs per law
at L2 seeds 474093 through 521093 by 1000. All ten linear controls
reproduce, including their decisions at the original cutoff.
The independent product-grid projection agrees within 3.6e-12.
The fitted scores here carry no prospective risk guarantee.

| Law | Group | Count | Linear score | Old margin | Fitted margin | Fitted score interval | Choice |
|---|---|---:|---:|---:|---:|---:|---|
| Spindle | wait | 48 | 7.30748 | 7.8737 | 10.9665 | [10.2238, 10.2244] | fit |
| Spindle | apparatus | 849 | 5.79245 | 6.0751 | 9.9356 | [9.1384, 9.1388] | fit |
| Spindle | report | 8387 | 1.91695 | 2.3006 | 6.4152 | [5.8219, 5.8221] | fit |
| Spindle | home | 7054 | 1.51168 | 0.9890 | 6.1913 | [5.7475, 5.7477] | fit |
| Spindle | reverse | 102 | -0.12850 | 31.2849 | 31.1860 | [-0.1982, -0.1977] | old |
| Loom | wait | 48 | 3.05525 | 3.2639 | 4.9499 | [4.9042, 4.9049] | fit |
| Loom | apparatus | 849 | 2.77274 | 2.4210 | 4.4990 | [4.3340, 4.3344] | fit |
| Loom | report | 8387 | 0.76810 | 0.9456 | 2.8897 | [2.4991, 2.4993] | fit |
| Loom | home | 7054 | -0.04622 | 0.3447 | 2.8092 | [3.1661, 3.1663] | fit |
| Loom | reverse | 102 | -0.42330 | 28.9085 | 28.8867 | [-0.4848, -0.4843] | old |

All four primary predicted margins meet the [booking rule](ENVELOPE_PLAN.md).
On the same historical signs the improvement comes from changing
the direction. The comparison between panels also changes the
settings and adds 621 signs per law. It cannot isolate a sample-size
effect. On replication even the linear Spindle report score exceeds
the cutoff. The linear Spindle home score falls to 0.4784.

### Which groups give information?

On replication the report partition contains 4,247 singletons and
the home partition 2,684. All singleton residuals vanish at the
declared tolerance. Of 7,666 report groups with full row rank, 1,165
give a nonvanishing fitted residual on Spindle and 1,144 on Loom.
For home the counts are 1,180 and 1,189 out of 5,824 full-rank groups.
The full-rank groups together contribute about 0.875 and 0.310 to
the lower report margins and 0.971 and 0.385 to the lower home
margins. The gain also uses the geometry of groups with a nonzero
left null space.

| Law | Group | Forecast distance to hull | Largest local upper dual gap at | Widest support interval at |
|---|---|---:|---|---|
| Spindle | report | [6.5258, 6.8387] | (1, −1, 1, 0, 2) | (2, 1, 3, 1, 9) |
| Spindle | home | [6.4347, 6.7984] | (1, 286) | (4, 25) |
| Loom | report | [3.0244, 3.3463] | (1, 1, 1, 1, 2) | (16, 1, 1, 1, 18) |
| Loom | home | [3.0079, 3.3630] | (1, 58) | (4, 190) |

Keys follow the field order above. Total normalized support width
stays below 0.000575 across both panels. The widest individual
contribution on replication is below 0.0000156 for Loom at wait 36.
The distance brackets leave the exact nearest mixture open.

## 2b · Shared records

Both homes recover the same appointments after delivery. Each seal
checks the receiver's own receipt. Match by settlement, local report
and receiving home. The two deliveries count once. For each pair the
repair and field files match across laws. All 192 standalone histories
pass byte replay and both deliveries. Each panel stands alone.

| Panel | Law | Manifest SHA-256 |
|---|---|---|
| Historical | Spindle | `42742fb086bf672daaa0dca8c1e9354fa06b27819c427a64597d7dc18db84deb` |
| Historical | Loom | `e2702e11ad55d955aca92e5dc89fb786fb572c866fc7b2702f36689c379df67e` |
| Replication | Spindle | `cb666e1f646b4b2af7ba114b39bdf4f3453c509b52a8f4820ee46ac9fa6885e6` |
| Replication | Loom | `db6ab571138a554d960479b6b4451f36e560b51c3c9278df09833ad00ef3db7c` |

Independent direct rotations give maximum absolute differences from
the incoming forecasts below 1.04e-9 historically and 3.40e-10 on
replication. This is a numerical comparison of readers with common
physical inputs. No independent duration, proper time, geometry,
particle, unique law or OpenWave result follows. A detector sensitive
to additional recorded history could imitate transport. A next test
could add the previous reset location to the home calibration and
measure expected separation on existing settings before booking
any further signs.

## Why a full-rank group can still contribute

Allow a common triplet rate \(x\) on the recorded path and a common
total doublet phase \(z\) in each group. Write
\(T_i=\sum_j a_{ij}\exp(-ijx)\) and
\(p_i=|T_i+c_i\exp(-iz)|^2\). The [linear projection](receiver.py)
allows the real Fourier columns to vary freely. The phases of the
actual analyser link these columns. For example, two probabilities
\((1+\cos z)/2,(1+\sin z)/2\) span two independent columns. Their
sum reaches only \(1+1/\sqrt2\). The normalized gap to two ones is
\((\sqrt2-1)/2\). Letting each row choose its own phase erases the gap.

For signed weights the [support](envelope_support.py) is the highest
possible weighted mean. At fixed \(x\) the sum is
\(D+2\Re(e^{-iz}Q)\), with \(D=\sum_i w_i(|T_i|^2+|c_i|^2)\)
and \(Q=\sum_i w_i\overline{T_i}c_i\). Take \(z=\arg Q\), or zero
when \(Q=0\). The support is the maximum of \(D+2|Q|\) over the
circle. Add the separate group supports. Every convex mixture obeys
that same bound by linearity.

The code writes \(D=\Re\sum_j d_j e^{ijx}\) and \(Q=\sum_j q_j e^{ijx}\).
For every fixed \(z\), twice differentiating the signed sum bounds
the magnitude of its second derivative by
\(\sum_j j^2(|d_j|+2|q_j|)\). With this bound \(M\), linear
interpolation on a cell of width \(h\) costs at most \(Mh^2/8\).
Maximize over \(z\) after interpolation. The larger endpoint support
plus this cost covers the whole cell, even at a zero of \(Q\).
Each endpoint supplies a feasible lower bound. Bisect the cell with
largest upper bound, keeping both children and the wrap cell.

The [design](envelope.py) starts at diagonal power, the uniform phase
average. Each step moves toward an available common-angle vector.
The stored fractions define a feasible mixture \(q\) even if the
finite search misses a maximizer. The [freeze](ENVELOPE_FREEZE.md)
sets the budget. The clipped forecast \(t\) only supplies a target.
The final score uses raw probabilities. For the stored residual \(v\)
and exact mixture residual \(r=t-q\), the dual gap is at most
\(H_{\rm upper}(v)-v^\top q+\sum_i |r_i-v_i|U_i\), where
\(U_i=(\sum_j|a_{ij}|+|c_i|)^2\) bounds both probabilities.
The distance from \(t\) to the joint convex hull lies between
\(\max(0,w^\top t-\sum_g H_{g,\rm upper}(w_g))\) and
\(\|t-q\|_2\) for the chosen unit direction \(w\). A small upper
bound would only witness a mixture.

The certificate starts at the binary64 components reconstructed by
[the path reader](calibrate.py), the binary target, directions and
mixture parameters. Arb and Acb enclose all subsequent support,
mixture, spacing, norm and score calculations. Outward binary
endpoints are checked against the balls. The optimizer and numerical
ranks guide the direction only. The certificate does not include
model error or rounding in path reconstruction. The [second calculation](envelope_cross.py)
uses native link updates and direct five-component rotations for the
incoming forecasts. It also expands the mixture masses, samples four
doublet phases at each of 256 rates and checks the support with a
separate row-wise curvature estimate. That check uses floating point.

## What the risk assumes

The [reader](split.py) matches the two firing masks. The path reader
uses only nonzero status, and the appointments are checked against
transaction words. A packed copy retains only report, receiver, age,
triplet coefficients and doublet amplitude. The extra columns are
wait, charge and crossings. Reversing both answer streams before
extraction preserves selection and settings. The [scorer](envelope_replay.py)
records the ten designs and their hashes before using either sign vector.

In the pinned Collider, [repair and field](https://github.com/muellerberndt/large-defect-collider/blob/5e1371f8276a9b01989c3dbc855c178da660f31d/docs/kernel/loom.js)
use the preparation stream. The hand uses stream 637 on Loom or
638 on Spindle. [Each analyser](https://github.com/muellerberndt/large-defect-collider/blob/5e1371f8276a9b01989c3dbc855c178da660f31d/docs/kernel/weave.js)
draws one uniform variate per active sign and resets to the same
state on either answer. Signs do not control the next appointment,
field or termination. This supports conditioning on the disclosed
settings in the independent binary instrument model. A fixed sequence
of pseudorandom numbers supplies no proof of independence.

With plus indicators \(Y\), score \(S=w^\top Y-\sum_g H_g(w_g)\).
Under independent binary draws conditional on settings, Hoeffding
bounds a unit-weight upper tail by \(\exp(-2t^2)\) for any allowed
mean vector. Ten tests at 0.0001 each cost at most 0.001 by the
union bound, allowing dependence across tests and laws. A shared
random setting can induce dependent signs. The mean support alone
does not justify this tail for such sampling. Use
\(t_0=\sqrt{\log(10000)/2}\) and require the lower score above
\(t_0+10^{-6}\). The simultaneous lower bound on root mean square
probability error is \(\max(0,S_{\rm lower}-t_0)/\sqrt N\) by
Cauchy–Schwarz. This risk applies only to the frozen replication.

## Replay

From the repository root use [the pinned packages](../../../../requirements.txt)
and a clean [standalone Collider](https://github.com/muellerberndt/large-defect-collider/tree/5e1371f8276a9b01989c3dbc855c178da660f31d).
This run used CPython 3.12.13, NumPy 2.3.5, SciPy 1.18.1,
python-flint 0.9.0, pytest 9.0.2 and Node 22.22.3. Set STANDALONE
to that checkout. OUT must be an empty directory outside both trees.
Leave enough space for both raw archives and the per-group files.
The small [offline checks](test_envelope.py) use the tracked L2-7093
settlement and synthetic inputs. They require no download.

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
P=model/candidate_laws/unison_spindle/registration
p=model.candidate_laws.unison_spindle.registration
test "$(git -C "$STANDALONE" rev-parse HEAD)" = 5e1371f8276a9b01989c3dbc855c178da660f31d
test -z "$(git -C "$STANDALONE" status --porcelain)"
python -B -m pytest -q -W error -o consider_namespace_packages=true "$P/test_receiver.py" "$P/test_envelope.py"
python -B -m "$p.fresh" "$OUT/receivers" "$STANDALONE" --receiver
python -B -m "$p.receiver" "$OUT/receivers" > "$OUT/baseline.json"
python -B -m "$p.test_receiver" "$OUT/receivers"
python -B -m "$p.envelope_replay" "$OUT/receivers" "$OUT/pilot" --verify "$P/envelope_pilot.json"
python -B -m "$p.envelope_cross" "$OUT/receivers" "$OUT/pilot"
python -B -m "$p.envelope_book" "$OUT/new" "$OUT/pins.json" --generate "$STANDALONE"
python -B -m "$p.envelope_replay" "$OUT/new" "$OUT/replication" --replication "$P/envelope_replication.json" --verify "$P/envelope_replication.json"
python -B -m "$p.envelope_cross" "$OUT/new" "$OUT/replication"
python -B -m model
python -B tools/check_links.py
~~~

For existing archives omit generation. The [booking reader](envelope_book.py)
can rebuild pins without the generation option. The initial replication
uses those pins. A replay uses the deposited pins before extraction.
The [replay check](envelope_replay.py) compares the full serialized
receipt, with absolute tolerance 1e-8 plus relative tolerance 1e-10
for floats. Hashes require exact matches. A change of numerical build
can change the design hashes. Investigate such drift before interpretation.
The external group files contain all keys, sizes, ranks, row nullities,
mixture steps, dual bounds, directional contributions and support bounds.
The receipt authenticates these files by their content hashes.

## Time and resources

Generation and byte verification took 10 min 06 s for the public panel
and 12 min 01 s for the replication including manifest reconstruction.
The two primary analysis runs took 3 min 08 s and 3 min 07 s.
Peak resident memory reported by GNU time across these four commands
was 346,260 KiB per process. The raw archives occupy 141 and 130 MiB.
Each external analysis directory uses about 39 MiB.

## Scope and provenance

The base is upstream 948b6431786ea44440c48cedd56be35832d502db,
the merge of PR 1380. The registration tree matches
fb21b5380965afabba1f30f47bc359950f7208a0. HOLD and COUNTERFLOW
test other alternatives. This local calculation extends the receiver
test. Plan 0e2db64a2, implementation 61c168ac2, freeze 878fb2136.
The coding agent was Codex. The owner's session display identifies
GPT-6.3-Astra high. The base submission template lists GPT-6.2 Astra.
Eligibility of this session for submission is unconfirmed.

Two initial toy test errors concerned the expected wrong-phase sum
and a Python list used for the two independent phases. The wrong-phase
sum equals one. A first replay check compared in-memory tuple keys to
JSON lists and failed despite identical files. Commit 78f9bc3ee
compares serialized receipts. No scoring rule changed. The analytic
and mutation checks cover sign, conjugation, the wrap cell, loss of a
support bound, leakage and duplicate answers.
