# Do measurements at settlement locate the field energy?

**Yes, with an additional instrument.** Both the noncentral
electric energy and the loop potential are higher on average
in the branch with more charge transfers. All 32 histories end
with only singles. The [original loop record](../twins/FIELD.md)
stops one update short of that measurement.

[Plan](PLAN.md) · [Complete executions](run.py) · [Manifest](sample/manifest.json)
· [Extra receipts](sample/receipts.json) · [Results](result.json)
· [Forecast comparison](forecast.json) · [Reproduction](../REPLAY.md)

## 1 · Which measurements are new?

Run the entire [Shuttle repair](../law.py) on the sixteen neutral
L1 openings of [Twins](../twins/README.md), with both original
continuations. A and B share the first active write. From write
two they have independent contact streams and continue using the
same hand stream. Neither receives a pulse. Check each run under
the other legal order. Compare the original packets and seals
byte for byte. The only new files per history are the detector
journals. SHA-256 of the native and extended manifests respectively

~~~
997c9651a9c9662f3ee743e649382082b585eb15cc8e807ad4709bafad08b0b3
6671baba670eab7bb5fabf2d871af104dabee676346e8ab8c217c4c692e3178a
~~~

One origin write has reference modular interval $\pi/(6\log 3)$.
On each of 2,372 active writes the [apparatus](probe.py) makes
two comparisons per link and one per corner. Each comparison
gets 4,096 independent binary draws. There are 120 links and
42 corners. This gives 2,739,830,784 draws before replay.
A shared outcome is copied to the incident homes and counted
once. Only the totals are retained.

* Send half of a maximally entangled pair across the opening
  link. Return it on the inverse link after the update. In
  each block of dimension $d=3,2$ record failure to return to
  the preparation. The probability is
  $p=1-|\mathrm{tr}(U'^\dagger U)/d|^2$ in that block.
* Interfere a five-level pair sent round the updated corner
  circuit $W$ with a stationary reference. Record the dark port
  with probability $(1-\mathrm{Re}\,\mathrm{tr}(W)/5)/2$.

This supplies repeated nondisturbing access, coherent references
between writes at both ends, independent preparations, closing
circuits and enough exposure time. The simulation gives these
operations no feedback or extra ticks. Whether a native hand can
implement them remains open. A phase common to a block is invisible
to its return detector. [Controls](test_audit.py) include exactly
that change, the identity, resolved turns and an independent
audit of every draw.

Each home commits to its own readings, the preceding local and
neighbour commitments and the native journal root on each write.
The [delivery check](journal.py) verifies the same packet set and
the native seal at every home, 2,560 receptions. It separately
decodes the two inboxes at 0 and 79. The added receipt binds the
native seal and the new report in that direction only. The original
seal alone says nothing about the extra counts.
[Corruption tests](test_journal.py) check both inconsistent copies
and coordinated changes against the commitments.

## 2a · What receivers can infer

The [reader](read.py) uses delivered counts, chart incidence and
the transfer record. The action calibration gives $h=1/3$ and
corner weight $6/m$ for degree $m$. Twice the weighted dark
fraction estimates the potential. For the traceless part of each
block the [sharp inverse](INVERSION.md) gives a lower and an
upper function of $p$. Both are the linear term $dp/(10h^2)$
plus a nondecreasing remainder.

A single link return cannot exclude winding. Starting at zero,
the phase spread changes by at most $8/15$ per write under the
[specified kick](BOUND.md). A first crossing of $\pi$ would
require a miss probability at least 0.8217 or 0.9822 in the
respective blocks on an adjacent write. The largest simultaneous
upper limits are 0.2400 and 0.2889 rounded up. All histories pass.

The conditional family confidence is at least 99% for this
comparison, given the paths and ideal detector model. Allocate
0.0025 to the one-sided binomial checks across all writes.
Allocate another 0.0025 to the terminal intervals, half to
two-sided exact binomial intervals for all nonlinear remainders
and half to the two linear totals per history. Allocate 0.0025
to each pooled linear contrast. For weights $w$ on fractions and
error allocation $\delta$ use two-sided Hoeffding radius
$\|w\|\sqrt{\log(2/\delta)/(2\cdot4096)}$. Form the remainders
at the simultaneous endpoints before differencing. Each start
counts once in the mean. These errors cover detector sampling
on this panel. They do not cover a new population of starts.

| Terminal contrast in action units | Lower | Upper | Earlier forecast using law arithmetic |
|---|---:|---:|---:|
| Noncentral kinetic | 2.000 | 3.517 | 2.754 |
| Potential | 1.809 | 2.088 | 1.960 |

For example A of L1-840023 has 148 extra transfers. Its lower
limits on the two differences are 1.68 and 3.50. B of L1-840053
has 19 extra transfers and a **lower** potential by at least
0.18. Across the panel each arm separately has at least 8.27
noncentral kinetic and 13.72 potential units left at settlement.

The [check](forecast.py) retains all 64 terminal predictions
from the earlier law calculation. All are within the measured
intervals. The alternative exponential and derivative miss
potential on L1-840048 A, 840111 A and 840125 B. Shifting the
input by one spacing also misses kinetic energy on 840048 A.
These are numerical controls on the same reported currents.
The result checks reproducibility under the implemented arithmetic.
It gives no general guarantee about numerical accuracy.

## 2b · What follows physically?

The [native signs](../turn_test/README.md) independently
challenge purely scalar transport. Resolving two terminal
energy terms requires the extra comparisons above. The two
endpoints in a pair are separate settlements. Their difference
does not measure a causal effect per transfer, radiation or
a persisting species. The [optical consequence](BOUND.md)
requires identification of stress, null balance, coupling
and geometry. See the [clock comparison](../redshift/README.md)
and [energy balance during motion](../comoving/README.md).
