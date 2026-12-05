# Can five agreed events fix a local metric without radar?

**Ten elapsed-time comparisons between five shared events can fix one
flat 3+1D cell.** The beginnings and ends of the clock paths are
the observables. The fitted cell is a description of those
comparisons, not an object that holds them. The instrument does not
use a shared clock zero, labelled directions, an echo speed, or a
count of intervening journal events. It does need clocks on calibrated
freely travelling geodesic paths in a common locally affine patch.

## The Level 1 targets

Use the archived current electric release
`20261203-electric-seams-v1`. Keep observer 0's first home record as
the lower tip. Stop at the earliest later commit whose credited
history supplies six mutually ordered events including the two
tips, across at least four distinct owners. The selected events,
in (owner, local version) notation, are

```
(0, 0) → (1, 2) → (3, 3) → (0, 4) → (4, 5) → (0, 6)
```

The receipt shows the verified custody path, including the
intermediate supplier at (3, 1). Observer 0's endpoints are six
Planck times apart on the agreed local commit convention. The other
versions label the records, not shared coordinate times. The archive
does not time independent, geodesic clock legs between those events.

This matters even if all the above event pairs are genuinely timelike.
Every witnessed edge in the credited path advances one local ordinal,
so the number of edges between comparable endpoints is just the rank
difference. Treat *all* those gaps as geodesic proper times and
polarization produces the rank-one Gram matrix $-vv^{\mathsf T}$ of
the version vector $v$. The resulting four-volume would be zero by
construction. This rules out the meter, not a four-dimensional
description of the records. It does not change the agreed local time
assignment to observer 0's own book.
[Authenticated event targets and exact rank foil](clock-simplex.json)

### First measure one clock leg, not ten

Observers **0 and 4** can both reconstruct the identified ordered
pair **(8, 2) → (1, 6)** in their own anchored intervals. Search only
their overlap for comparisons dated differently by the two
surviving stationary charts. Among the 495 eligible cross-observer
held pairs it gives the largest predicted difference, with the
earliest reception breaking ties. No clock reading was used to
choose this arm. The two charts predict **2.563** versus **1.869**
Planck times on a freely travelling clock between those endpoints.

This can be tested as one yes-or-no comparison. Start the properly
calibrated travelling hand at the first event. At the second event,
ask whether its second full tick has already occurred. The rank-three
chart says yes, the particular planar chart says no. The readings
remain separated even with net timing error of one eighth of a
Planck time. This is a bound on the clock's aggregate error, not a
demand to display sub-tick times. The named source and receiver are
different observers from 0 and 4, who must agree on the resulting
comparison. The instrument must date the free path between those
events, not a relay delay. A match rules out the other **specific
chart**, not every metric with its dimension.
[Frozen arm and exact forecast](held-arm.json) · [Tolerances checked in Lean](HeldArm.lean)

The follow-up separates the recorded relay from the required free
trajectory. On the authenticated relay, a parked or enabled
commissioned hand gives opposite second exposure bits on matched
routes. No proper second-tick reading was acquired. The broken
path instead gives a held first-tick prediction if a proper clock
and the intermediate milestones are qualified.
[Executed two-tick qualification](two_tick/README.md)

## Compare clocks instead of counting the journey

For five landmarks $P_0,\dots,P_4$, let $S_{ij}=(c\tau_{ij})^2$
be the independently measured squared timelike separation. In an
affine Lorentz patch a freely travelling geodesic clock reads that
separation. An arbitrary path's elapsed time is not a replacement.
The four differences $P_i-P_0$ have Gram matrix

$$
G_{ij}=\tfrac12(S_{ij}-S_{0i}-S_{0j}).
$$

If $G$ has one negative and three positive eigenvalues, it determines
the flat 3+1D simplex up to an isometry. Its proper four-volume is
$\sqrt{-\det G}/24$. One can check this directly with the
signed Cayley–Menger determinant. Fifteen independent clock legs
are not necessary for an initial fit. Use ten to fit the first
five events, use four to localize a sixth up to a reflection, and
keep the last squared separation uninspected until the forecast
is fixed. This test assumes every such endpoint pair belongs to a
local domain where the clock can measure the appropriate geodesic
interval. [Lorentzian simplex distance geometry](https://arxiv.org/abs/1110.5694)

The exact flat reference has $\det G=-16$ and a reconstructed
four-volume **1/6** in reference length units to the fourth power.
The independent signed determinant is 256. All the clock intervals
are timelike. Omit just the clock from $P_3$ to $P_4$ and a second
3+1D metric gives **2/15** while agreeing with the other nine
readings and the causal order. With all ten readings and absolute
errors at most 0.001 on each squared time in reference units,
the first metric's reconstructed volume lies in
**[0.147436, 0.186731]**, excluding 2/15 and retaining all three
spatial directions. The exact sixth-clock test predicts squared
values **10 or 14** before the last read. The held result 14 passes.
The deliberately wrong value 12 does not.
[Exact algebra, intervals and held control](clock-simplex.json)

This is a calibrated *reference test*, not a new acquired proper
metric on Level 1. On the native target, start by identifying one
independently timed transverse travelling clock between a pair
that the competing order-compatible charts date differently.
Test that changing the service duty does not change the identified
free-flight comparison. Only then qualify enough legs to build a
cell and hold one forecast out. To infer growth of the entire
interval, observers would still need accepted cells covering its
relevant region, with consistent overlaps and an error bound for
curvature, boundary gaps and refinement. A single calibrated cell
would be progress, not a measurement of the volume of its entire
causal history.

```sh
p=model.candidate_laws.reciprocal_seam.openwave.row_28.emitting_beacon.geometry.clock_simplex
python3 -B -O -W error -m "$p.measure" --verify
python3 -B -O -W error -m "$p.held_arm" --verify
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_28/emitting_beacon/geometry/clock_simplex/HeldArm.lean)
```
