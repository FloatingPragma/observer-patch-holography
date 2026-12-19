# A held clock beside a measured source

**Home 12 sees a change in its electrical readings while it keeps the same
hand.** The hand's sign at the third close distinguishes its ordinary
rotation from a missing final turn. A rotation slowed by 20% remains
compatible with these signs. This comparison calibrates one detector.

[Plan](PLAN.md) · [Preparation](run.py) · [96 archives and seals](view/manifest.json) · [Reader](read.py) · [Results by start](report.json) · [Checks](test_clock.py)

## 1 · What stayed at 12

This controlled L1 preparation differs from the [moving release](../PLAN.md).
For each of 16 seeds we crossed signed excess $q=\pm1$ at 12 with the two
polarities of a double and vacancy at 0 and 4 and a blank of two singles.
We conditioned the initialization, ballot, opening contrasts and six
second-close errors as specified in the plan. We ran full Thread with the
Collider service, checked a second execution in late order and saved every
history. Active repair ended at write 3. Receivers 0, 4, 12, 13, 15 and 79
agreed on each complete active history at their seals at label 15.

The reserve at 13 passes the opposite excess to 15. The pair 15 and 12
then splits evenly. Its recorded word keeps 12's original hand in place,
with no prior read or reset. A transported hand would require the incoming
lineage and the link rotation. This route removes both complications.
The observable is a single signed reading at 12 on its third active
close. Its modular reference increment per write is $\pi/(6\log 3)$.

## 2a · What the same observer can distinguish

The reader checks all receipts, then uses 12's delivery. On 0–4, averaging
the first squared closing readings of the two polarities and subtracting
the blank, all divided by 12, gives $1/12$ within $3\times10^{-16}$.
This electrical contrast uses matched errors. On 12's own seams the first
closes agree. On the second close, the signed sources shift the readings
toward 8 and 16 in magnitude by **0.1328538026 to 0.1328538081**. The
off-ring seam toward 15 stays fixed within $10^{-11}$. The changes follow
from the recorded loop impulses with maximum residual $5.6\times10^{-16}$.
For each incident loop of length $m$, weight its change in
$(2\,\mathrm{Im}\,\mathrm{tr}_3-3\,\mathrm{Im}\,\mathrm{tr}_2)/5$
by the oriented seam coefficient $\pm2/m$ in [the reader](read.py).

Within every source triple at fixed $q$, the ordered contacts at 12 and
their pulse contrasts agree. The free turn and ordered pulses acting on
the original reset therefore predict the same positive probability across
source settings, within $4.5\times10^{-16}$. A second calculation by
matrix exponentiation agrees within $5.6\times10^{-16}$. This invariance
is conditional on the matched route. The stimulated electrical readings
can change other routes.

## Sensitivity to the last turn

For the designated signed arm per seed we varied only the third free
rotation in the forecast. The first two retain their ordinary values.
Across 16 trials we observed 6 positive signs, with 4.21 expected at full
rate. The blank had 5. In the two signed arms the hand draws on rank 3
and in the blank on rank 1, because two earlier source readings occur
only in the signed arms. Three designated signs differ from the blank.
These differences cannot isolate a clock response.

| Final turn relative to ordinary | Mean absolute shift in positive probability | Log likelihood ratio favoring ordinary | Rival tail | Test size | Power at ordinary |
|---|---:|---:|---:|---:|---:|
| 0 | 0.1501 | 3.3394 | 0.002862 | 2.48% | 44.59% |
| 0.8 | 0.0338 | 0.1779 | 0.246467 | 2.50% | 7.09% |

Condition on incident settings and assume independent calibrated sign
draws across seeds. For each rival the reader sums the product probabilities
of all $2^{16}$ sign patterns at least as favorable to ordinary as observed.
Power sums ordinary probabilities over the rejection region at a one-sided
level of 0.025 per rival. These patterns are a sampling distribution.
Only the 16 measured signs enter the observed statistic. Other arms share
draws and count only in matched checks. Low power precludes a useful
small-slowdown bound here.

## 2b · Which gravity premise remains open

The [clock and attraction propositions](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
require a calibrated active mass, geometry and field equation. Identifying
this transient electrical contrast with a static gravitating mass would
require another argument. The records supply no calibrated radius, elapsed
time per contact or synchronized distant clock. A useful next comparison
would retain the same hand and vary the source over several free turns,
with an independently calibrated second clock and fixed incident steering.

## Replay

From the repository root, verify the delivered measurements and the
independent pulse, path and discrete likelihood checks.

```sh
m=model.candidate_laws.unison_thread.source_release.clock
d=model/candidate_laws/unison_thread/source_release/clock
.venv/bin/python -m "$m.read"
.venv/bin/python -m pytest -q "$d/test_clock.py"
```

To repeat the full preparations and late replays with the pinned sibling
Collider checkout, use a fresh directory. Compare history hashes and seals
in the two manifests.

```sh
work=$(mktemp -d)
.venv/bin/python -m "$m.run" ../large-defect-collider "$work/clock"
diff "$d/view/manifest.json" "$work/clock/manifest.json"
```
