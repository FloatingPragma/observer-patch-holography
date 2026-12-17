# Two apparent directions, one near reply

**OW-27 · 2a → 2b.** Fork 204 admits a transverse branch in every
World view. Can one clock measure the excess delay on that branch
at two mirrors, as in the [proposed angular test](../row_26/alternative.md)?
In this monitored follow-up **the nearer replies are the same event**.
The farther replies have distinct records and identical prompt times.

[Replay](bearing_candidates.py) · [Simulated counts](bearing_candidates.json)
· [Independent checks](test_bearing_candidates.py)

## Who can tell the arms apart?

Use the [17 archived rows](../../research/holography/common/settled/walk/extend.json)
of Level 202 job `20261216-v5-r13952-02`, shot zero. The receipt pins
the manifest and extract. Add 1600534000 to the names below. The archive
supplies the enrollments, priorities and seven opening journals.
Supply an isolated tree, fixed exterior, blank links, activation and fresh
monitored copies under [v5 release](../../SPEC.md#release-and-detection).
Use all six tree contacts. Their priority list gives this repeated schedule.

| Layer | Pairs |
|---|---|
| 0 | 550–729 and 730–777 |
| 1 | 729–731 (source) |
| 2 | 731–728 |
| 3 | 728–776 and 731–730 |

At station 1, immediately before layer 1, put one neutral 4 among vacancies
with amplitudes $(2,i)/\sqrt5$ at (729,731). This moves the
[prompt preparation](../row_26/PROMPT.md) to the common sending pair.
Record departure at 731 with probability $\alpha=9/10$. On success,
record position after every layer. Count every subsequent appointment of
729–731 including waits. Stop on first presence at the source **before**
its turn, or after two such checks. Match the local reports by trial.
The sample draws from the exact stopped probabilities, with one trace
entry per layer after launch up to the stop.

| Record | Extra source visits | Probability | Count of 262144 |
|---|---:|---:|---:|
| Refusal | 0 | 1/10 | 26392 |
| Present at both near contacts | 1 | 9/40 | 58548 |
| Via 730–777 | 2 | 9/160 | 14952 |
| Via 728–776 | 2 | 9/160 | 14619 |
| No return by the deadline after departure | — | 9/16 | 147633 |

Every touching turn after departure chooses fairly. To return in one
visit, remain at 731 on **both** 731–728 and 731–730. Calling either
one the near reflector selects the same complete history, of probability
$\alpha/4$. For the far returns the marker must move to 730 or 728,
stay there at the far contact and come back to 731. It also stays at
731 on the other branch's turn, before or after the excursion.
Each path costs four fair choices, hence $\alpha/16$. The native matrix
check exhausts histories through the deadline. All five simulated
frequencies agree within .006, with joint Hoeffding failure bound below
$10^{-7}$ for independent trials. These are monitored material transfers.
A fixed delay from this schedule alone cannot yield a gravitational delay.

## What do the projections decide?

As a candidate ruler take Euclidean contact midpoints in each of the
[28 views](../world/lens_archive.py). No observer is placed at a midpoint.
Starting at 729–731, the successive steps to 731–730 and 730–777
are both $(-2,-a,-1)$ where $a=1$ or 2. The steps to 731–728 and
728–776 are both $(-1,0,0)$. Thus both branches look straight, but their
angle differs between charts. The last two columns give **every**
other forward contact with $0<\sin\psi\le .10$ among the 17 registered
links with both ends in this extract. Each angle uses the displacement
from the same source midpoint relative to the first branch.

| Views | Second branch $\sin^2\psi$ | 770–771 | 781–783 |
|---:|---:|---:|---:|
| 14 | 1/3 | 1/393 | 1/339 |
| 14 | 5/9 | 5/1854 | 5/1449 |

The two small-angle displacements are nonparallel in every view.
The [ten-home guide](../baryons/GUIDE.md) itself is collinear throughout.
This rules out finding two collinear small-angle targets by this midpoint
rule, even with the [wider angle allowance](AIM.md). A physical null
ray could follow a different curve.

**Held endpoint control.** On the original isolated eight-home fork line
replace just the last home 780 by 781, leaving the other exit blocked.
The last priority changes from 5 to 4 and the layer list stays identical.
A separate [charged pilot](../echo/pilot.py) places 5 among 1s.
In either direction asking at the other endpoint at its first arrival
changes the sender's return probability by +.002053 after seven additional
sender visits on either line. This tests actual endpoint access. A prompt
reflection on its incident contact need never deposit a marker there.
Identical timing survives a changed projected direction.
[Positive occupancy on both arms](occupied_mirrors.md) distinguishes
the routes and tests all first-return appointments. Independent
local angular calibration, matching shells, identified light and a
proper clock remain open.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_27
.venv/bin/python -B -m "$p.bearing_candidates"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_bearing_candidates"
~~~
