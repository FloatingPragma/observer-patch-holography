# How fast does the causal interval of observer 0 grow?

**On the complete Level 1 sphere, observer 0’s closed causal interval
grows from 1 to 120 recorded events.** If each of its 11 productive
local intervals is assigned one Planck time, the net increase is
**119/11 = 10.82 events per Planck time on average**. The largest
single increase is **28 events** going from version 9 to 10, and the
last increase is **11 events**. There is no constant growth rate.

| Observer 0 local tick | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Events in the closed interval | 1 | 2 | 6 | 9 | 15 | 21 | 32 | 43 | 62 | 81 | 109 | 120 |
| Added since the previous tick | – | 1 | 4 | 3 | 6 | 6 | 11 | 11 | 19 | 19 | 28 | 11 |

An event is a named owner's home record or a distinct productive
book commit, not a record copy or an owner counted once. The two tips
are observer 0’s home record and its chosen later commit. For each
event retain the immediately prior home commit and each neighbour
snapshot credited with providing a new fact. Follow all such
dependencies backward from the later tip and keep exactly the events
that also descend from the home record. The endpoints count. That
procedure measures $D_v=J^+(O_0,0)\cap J^-(O_0,v)$ in the
versioned record order, without assigning a global time to other
owners. The whole causal past at the final tip contains 396 events,
but 276 do not descend from the home record and are not in $D_{11}$.
The older number of known origins was 80, which asks a different
question. [First-known origins](README.md)

## Independent rerun and broader edge control

The checker decodes the current flux-enabled native receipts and
validates each credited source, load, slot and prior version. It
then reruns the asynchronous native kernel and reproduces every
archived first-arrival word and every credited parent at both
levels. The verified run manifest and journal digests accompany the
full counts. We separately add every enrolled peer consultation,
including an available last sealed snapshot, even when that
consultation credits no new fact. This broader order preserves the
original archived records but may add causal relations.

| Complete sphere | Observer 0 final productive tick | Credited closed-interval events | Credited event gain per $t_P$, mean | Closed interval with all consultations |
| --- | ---: | ---: | ---: | ---: |
| Level 1, 80 owners | 11 | 120 | 10.82 | 154 |
| Level 2, 320 owners | 24 | 874 | 36.375 | 1,104 |

For Level 1 the broader rule gives 153/11 = 13.91 added events per
$t_P$ on average. That change is a boundary of the observable,
not a statistical error. The main count uses only archived
credited influences. Counting a possible read as an influence is
a distinct rule. The complete per-tick results are deposited for
both rules and both sphere levels. [Exact causal growth and provenance](causal-growth.json)

**Scope.** The result counts a native causal set of agreed records.
The time label $t_P$ here is the requested local conversion for
observer 0 only. Neither a 3+1D geometric embedding of this whole
order nor a constant proper-volume per event is provided by the
archive. Those are additional constraints if the count is to be
expressed as a growth in geometric volume. The quoted event-count
rates do not rely on those constraints.

```sh
python3 -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_28.emitting_beacon.access.causal_growth --verify
```
