# Observer 397 sees a second field response one write later

**1 · 2a · 2b.** In the [three L3-1643001 repeats](../one_write/FORK.md) the long
and short vacancy routes give 397 the same return on 55. Their first field
differences at 397 on 56 touch the changed transfers directly. **Corner 491
first differs on 57.** None of its own seams has a changed transfer on any
of these three writes. The two other corners at 397 first differ on 56.
This is a retrospective comparison of settled records from the candidate
Unison Thread. It leaves the final law and physical geometry open.

[Reader](read.py) · [Seals, changes and controls](audit.json) ·
[Preparation](../one_write/FORK_PLAN.md) · [Production and repeats](../one_write/REPLAY.md)

## 1 · One closed difference of recorded transfers

All three runs share the rare change of closing error on 394–441 on 54.
Subtract the short run from the meter-only long run. The two deliveries
agree through 54. On 55 the order of the opening pair on 394–441 is
reversed. Let $J_e$ be the change of load at the lower numbered end
during one encounter. Both endpoints give opposite changes. On 55
the only differences in $J$ are

| Seam | 392–440 | 394–441 | 392–395 | 440–443 | 394–395 | 441–443 |
|---|---:|---:|---:|---:|---:|---:|
| Long minus short | −1 | +1 | +1 | −1 | −1 | +1 |

This vector is exactly one oriented boundary of corner **335**. At every
home the differences sum to zero. The final loads of the write agree.
All gains agree again from 56 through 78. After 55 the first appointment
difference anywhere is on 70, the first word difference on 74 and the
next gain and load differences on 79. Changes of hand signs do occur
earlier. The [kernel](../../unison_shuttle/law.py) uses the signed
transfer and the existing link for the field update. No hand sign or new
offer pulse enters that update separately after initialization.

In the second control, `shortfar` also reverses the offer on 392–440.
Across all 1,179 writes its only difference from `short` in the opening
columns is that swap. All words, appointments, gains, loop and closing
reports agree. A hand sign first differs at home 392 on 356. The blank
is specific to the field and transfers.

## 2a · What first reaches 397?

Each origin counts $\pi/(6\log 3)$ per active write on its reference
modular clock. The comparison uses the same encounter labels across
trials. It assigns no durations to slots. Below, a changed loop means
a difference in at least one of its four real reports.

| Write | Different gains | Different loops | Different closes | Changed loops at 397 |
|---|---:|---:|---:|---|
| 55 | 6 | 0 | 6 | None |
| 56 | 0 | 7 | 30 | 153, 487 |
| 57 | 0 | 19 | 72 | 153, 487, 491 |

A transfer enters the closing report immediately. The loop report
precedes this update. One step later, a loop touching the changed
seams has relative phase $\exp(i c/9)$ on the three-component trace
and $\exp(-i c/6)$ on the two-component trace. Here $c$ is the signed
sum of gain differences along that loop. This follows from the
block-scalar kick and the [declared step](../../unison_loom/connection.py).
Each corner uses the traversal of its own detector. At 153, 487 and 491
the sums are $1,1,0$. The first two readings allow this direct phase
explanation. At 491, any description limited to phase rotations from
its own gain differences still gives zero on 57.

A changed loop can change the force on its seams at the same write.
Only on the next write can those seams affect the next loops.
Induction from the six actual changes bounds the possible support.
No changed loop or close precedes that bound through 78. For the first
three writes every allowed site differs. The files retain exact float
differences and support counts. Tiny differences at later sites can be
sensitive to numerical precision.

### Check the local closing response

Let $B_{ve}$ be the direction of seam $e$ on loop $v$, positive from
lower to higher, zero off the loop. Write $m_v$ for its length. The two
traces give imaginary parts $I_3,I_2$. Removing one fifth of the total
trace per component leaves $(2I_3-3I_2)/5$ on the first block. With $C$
the closing reading and $\Delta$ the long minus short contrast, the
measured counterpart of the central electric update is

$$
\Delta C_t-\Delta C_{t-1}
=\Delta J_t - \tfrac13 B^\top
\operatorname{diag}(6/m_v)\,(2\Delta I_{3,t}-3\Delta I_{2,t})/5 .
$$

The arms share their meter errors. Each subtraction cancels the matching
errors at that write. No hidden link or fitted phase enters this check.
For all 1,920 seams on 55–78 the maximum residual is $9.3\times10^{-15}$.
The difference of the two opening midpoints also reproduces the
preceding closing difference to $2\times10^{-15}$ on 56–78. This checks a
same-write relation using distinct meters. It does not forecast the
absolute loop readings.

With only the paired local reports of 397, each seam has both required
corners. On 57 the four-channel difference at 491 has norm 0.0483041.
Leaving it out misses **+0.00897508** on each of seams 909 and 1769,
and nothing on 908. The gain-only alternative fails at this local
instrument under the shared noise protocol. A single independent
four-channel reading at 491 would be weak. With the two means known,
equal prior odds and independent Gaussian errors of variance three,
the ideal classification chance is
$\Phi(0.0483041/(2\sqrt3))=50.56\%$ for those fixed inputs.

## 2b · Scope and replay

Observers 397 and 440 agree within each run on all delivered active
reports. Their seals are 894 and 892 for the long history and 1,223 and
1,221 for each short history. A single observer never receives both
trials in one history. The imported version of 394 already distinguishes
these prepared routes at 397 on 56 [by the contact record](../one_write/FORK.md).
The later local signal tests propagation outside the direct transfer
support. Its origin is a distributed cycle. It supplies no unique range,
speed in a three-dimensional metric, or gravity measurement.

From the repository root, with the original archives available, run

```sh
python -m model.candidate_laws.unison_thread.route_audit.read ../runs/thread-one-write-162-fork
```

The manifest SHA-256 is
`70b47e90c98eb33034a94d87c0ce8bac0bcab71cd3129946448a00d7dd7194ed`.
The reader verifies file hashes, commitments, both receiver copies and
both sides of every gain. In `audit.json`, `changes` gives all nonzero
contrasts at 55–57 by seam or corner. The columns of `counts` are
write, possible loops, changed loops, possible closing reports and
changed closing reports. `first_after_55` and `first_at_397` refer
to differences between the two runs within their common active length.
