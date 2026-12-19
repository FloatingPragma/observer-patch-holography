# Repeat the survey

## 1 · Complete histories

**L2.** Follow the [176-history instructions](../conditional_entropy/REPLAY.md)
and the [earlier manifest list](../diamond/README.md#replay).
Use `DATA` for the two 48-booking comparisons, `RUN` for the
32 extra settlements and leave the included eight matched
Spindle and Loom histories in place. The two earlier sets
contribute 28 and 12. [records.py](records.py) checks the
previous final selection. Each private answer is checked at
its own receiver using [the delivery audit](../../unison_loom/seal_clock.py)
and the shared active digest. No reconstruction from a shorter
repair history enters the comparison.

**L3.** Use release `20261219-settled-v1`. Place the
[Spindle L3 files](https://dovybzrnzxfo1.cloudfront.net/local-replays/unison-spindle/20261219-settled-v1/spindle/zips/spindle-L3.zip)
and [Loom L3 files](https://dovybzrnzxfo1.cloudfront.net/local-replays/unison-spindle/20261219-settled-v1/loom/zips/loom-L3.zip)
under `L3` with paths such as `spindle/L3-1804/home.json`.
The [hash list](pins.json) includes the release snapshot of
the [Spindle manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/unison-spindle/20261219-settled-v1/spindle/manifest.json)
and [Loom manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/unison-spindle/20261219-settled-v1/loom/manifest.json).
The [reader](larger.py) checks the individual pins for all 32 files.
Each history includes 1,280 homes, the full active tape, delivery
versions and receipts. Both laws agree on the transactions,
reading occasions and analogue tape at matching bookings.

**Custody.** Use the original receivers at 0 and 319 or 0 and
1279, check their receipts, compare the independently unpacked
active reports and verify settlement. Both receivers can trace
the same exchange through the active writes. They cannot inspect
other people's private seal outcomes from those packets. Only
the audit uses the seed or manifest. The [sign predictor](hands.py)
receives neither. The four L3 histories were analysed previously
for other questions. The designs here document the order of
exploration and are committed with the results.

## 2a and 2b · Commands

From the repository root use the model environment with NumPy,
SciPy, python-flint and pytest. These commands replace derived
reports in this folder. The last Python module executes the full
Spindle law again on all four L3 bookings through consent,
delivery and seals. It retains comparisons against the original
deliveries. It adds no independent samples.

~~~sh
m=model.candidate_laws.unison_spindle.seal_survey
p=model/candidate_laws/unison_spindle/seal_survey
python -m "$m.records" "$DATA" "$RUN"
python -m "$m.geometry"
python -m "$m.enclose" "$DATA" "$RUN"
python -m "$m.active" "$DATA" "$RUN"
python -m "$m.larger" "$L3"
python -m "$m.plane" "$L3"
python -m "$m.direction" "$L3"
python -m "$m.audit" "$L3"
python -m "$m.replay" "$L3"
python -m pytest -q "$p"
(cd Lean && lake env lean "../$p/Survey.lean")
~~~

The tests also run from a checkout without the external archives.
They reopen a complete included L2 settlement and check saved
results, including the two-owner scale contradiction. Full L3
reproduction requires the linked files.

## How far does a fresh execution agree?

The [release platform](https://dovybzrnzxfo1.cloudfront.net/local-replays/unison-spindle/20261219-settled-v1/platform.json)
uses different numerical libraries from this local run on
Apple silicon with NumPy 2.3.5. We used the [actual unpulsed
law](../law.py) and the same starts. All four complete integer
transaction histories, winning comparisons and sign schedules
match. Analogue differences begin on write 2 and grow. None
of the four complete receipt pairs matches byte for byte.

| L3 Spindle | Active writes | First low opening error above $10^{-6}$ | First different active sign | Changed signs through stop |
|---|---:|---:|---:|---:|
| 1804 | 316 | 82 | 131 | 1,288 |
| 2804 | 112 | 87 | None | 0 |
| 3804 | 259 | 74 | 129 | 950 |
| 41004 | 272 | 77 | 122 | 872 |

The [replay report](replay.json) gives per-column maxima and both
receiver comparisons. The low and high openings share a mean.
Their differences reproduce within $4\times10^{-15}$ throughout,
even as their absolute levels diverge. Through the previously
specified write 24, all measured signs match and every analogue
difference is below $10^{-11}$. The [finer direction search](DIRECTIONS.md#full-probability-across-all-directions)
on the locally regenerated deliveries gives the same decisions.
The original signed packets remain the source of the reported
measurements. Later signs from different executions must be kept
separate. Exact agreement on the cause of every numerical
difference has not been established.
