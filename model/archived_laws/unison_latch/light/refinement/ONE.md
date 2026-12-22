# Six missing inputs at observer 18

**2a · One ordinary history at a time.** On two 320-home Unison
Latch spheres, observer 18 can reconstruct all **79 closes** at
18–33 from other readings in the same delivered history. Letting the
round chart select the inputs instead gives **55 of 79**. Both
reconstructions use the same field response. On 80 homes the two
input selections coincide.

[Reader](ordinary.py) · [Every comparison and receipt hash](ordinary.json) ·
[Checks](test_ordinary.py) · [L0 calculation](../ONE.md) ·
[Aperture experiment](APERTURE_PLAN.md)

## Which records enter?

Take only the unshifted, fully settled controls in the
[first L1](point.json.gz), [second L1](aperture.json.gz) and
[L2](fine.json.gz) archives. The reader works after delivery. It hides
all closes, loop reports, analyser settings and signs. An active origin
period is conditionally $\pi/(6\log 3)$ in modular units. No delivery
time or common physical time origin is inferred.

For each detector take its own current offers and measured gain.
For a source with assigned bin $b$, retain its first offers if
$b\le w$ and its gain on write $i$ if $i+b\le w$, with $w$ the target
write. Only the detector gets bin zero. Read the gains from the actual
comparison words in visit order. The reader predicts a close given
those transfers. It never predicts the transfers themselves.

Use the [L0 prescription](../ordinary.py) with the delivered number
of homes and the selected contact. Reconstruct the entrance rotation
from the offers, then apply the supplied Wilson kick, link drift and
local radial response. Omitted offers give identity links at opening,
and omitted gains are set to zero. Reuse a computed prefix only through
write $w-\max b$, when every input in it is admitted. The tests replace
excluded inputs by invalid values and check the result from scratch.

## 2b · Which timing comparison survives subdivision?

The [chart](chart.py) places points at the recursively normalized
midpoints on a regular icosahedron. For two distinct sides take the
least angle $\theta$ between their endpoints. The aperture bin is
$1+\lceil 2\arcsin(0.995\sin(\theta/2))/(1.26/2^L)\rceil$.
The first loop reading sets time zero. The incidence bin counts
steps between seams sharing a pentagon or hexagon. Compare with
allowing every first offer and all past gains, and with removing
the last admitted layer from every remote incidence input.

| Receiver and contact | Active closes | All past | Incidence | Aperture | Remove layer |
| --- | ---: | ---: | ---: | ---: | ---: |
| L1, 8 at 8–11, contact 61 | 249 | 172 | 172 | 172 | 0 |
| L2, 18 at 18–33, contact 60 | 79 | 79 | 79 | 55 | 0 |

Hits use absolute tolerance $10^{-9}$. The incidence calculation
agrees exactly with the unrestricted past calculation on all 328
writes here. Each kick reads one layer of incident links, and a gain
enters the next link drift. Induction gives this support bound on the
specified transfer. The incidence and aperture selections at L1 are
identical, so the reader evaluates their common selection once.

**Numerical control.** All 77 L1 misses occur on 202612903, the
125-write control. The first is at 47. The largest error is 0.00191246
rounded. Restoring the whole past changes none of them. Repeating the
calculation from the same offers and gains with the
[law's matrix multiplication and eigensolver](../../../unison_loom/connection.py)
in place of the [independent Taylor calculation](../../../unison_loom/reader.py)
matches all 125 here within $9\times10^{-16}$. This diagnostic shares
code and floating-point order with the simulator. Late agreement can
depend on the numerical libraries. All misses remain in the table.

**L2 on write two.** A source pair separated by $\theta=0.322642$
gives a travel angle of 0.321014 against the 0.315 budget. The chart
admits its opening at write three. Incidence admits it at write two.
This happens for sources **66, 72, 244, 246, 247, 249**.

| Opening | Recorded at 18 | Incidence | Aperture |
| --- | ---: | ---: | ---: |
| 202612909 | 2.535192 | 2.535192 | 2.474419 |
| 202612910 | 1.653311 | 1.653311 | 1.621786 |

Restoring just those six opening pairs recovers both closes. For
every later write $w$, a miss occurs exactly when at least one of
the six records a nonzero gain on $w-2$. The [tests](test_ordinary.py)
check that relation with the opposite home’s words. There are nine
such later misses on the first history and thirteen on the second.
The smallest of all 24 misses exceeds $2.5\times10^{-5}$. The
aperture also admits 85 sources earlier than incidence. Extra allowed
inputs alone need not change a close.

This retrospective comparison isolates a failure of the specified
input selection with the supplied transfer and zero extension. An
omission in the reader is a calculation, separate from a change in a
physical preparation. Neither agreement nor failure establishes a
unique spacetime or gravity.

## Separate check of the shifted controls

The [archive reader](acquire.py) verifies every delivery. Compared
with the matching unshifted history, no sign changes in the first
L1 set. All 24 shifts on 202612903 eventually change a hand reading,
the earliest at write 31. On 202612905 the negative shift on 40
changes one at write 12. At L2 the negative shift on 41 on 202612910
first changes one at 51. Later comparisons can therefore include
different subsequent repairs. No shifted history supplies a value to
the reconstruction above.

From the repository root run
~~~sh
python -m model.candidate_laws.unison_latch.light.refinement.ordinary
python -m pytest model/candidate_laws/unison_latch/light/refinement/test_ordinary.py
~~~
