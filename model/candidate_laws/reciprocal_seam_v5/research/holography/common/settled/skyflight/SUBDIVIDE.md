# Relative apertures on D's running clock

**2a · Timing measurement.** On the [same six homes](README.md), D compares
successive polar signs from one restored neutral. D supplies a new comparison
service. The [clock rule](SHARED.md) runs once across all accepted reports,
including across changes of service. No elapsed time is assigned to a booking.
[Receipt](subdivide.json) checks the Level 202 v5 manifest
e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a.
All new readings are simulated follow-ups.

For dyadic $n$, prepare level $i$ by using the tested word with probability
$i/n$ and the fair word 0 otherwise. Independent restored DB signs suffice
for every selector. For one report choose $i$ uniformly from 1 through $n$.
Draw independent signs at levels $i-1,i$ until they differ, keeping $i$
fixed and recording the attempt count. Admit the second sign together with
a fresh fair DB sign. The clock sees neither the index nor the number of trials.
A tally can be updated only on admission. D uses the same paired rule even
at $n=1$. The detector requires neither a radius nor a programmed flight time.

Write $r$ for the native mean polar sign, $0\le r<1$. At this single
orientation $r_i=ir/n$ and $y_i=\operatorname{atanh}r_i$. Disagreement
has probability $q_i=(1-r_i r_{i-1})/2$. Subtracting the probabilities of
the two ordered disagreements and dividing by their sum gives the conditional
mean
$$
\frac{r_i-r_{i-1}}{1-r_i r_{i-1}}=\tanh(y_i-y_{i-1}).
$$
Thus the accepted signs are independent with mean
$z=n^{-1}\sum_i\tanh(\delta_i)$, $\delta_i=y_i-y_{i-1}$.
These are differences along the polar statistical ray. The two unused
components of the [full angular instrument](../sky/METRIC.md) need not
follow this ray under a physical mixture of words.

D measures the gap between each sign and the $n$th later sign of its kind.
All overlapping gaps enter. Their sum telescopes to the sum of the last $n$
dates less the first $n$ dates. For fixed $n$ the [paired rate](../skytime/README.md)
$v=\sqrt{1-z^2}/\sqrt8$ and sign frequencies $p_\pm=(1\pm z)/2$
give limiting mean gaps $nv/p_\pm$. In the same units as the original test,
$$
D_n=(\bar\tau_- -\bar\tau_+)/\sqrt2=nz/\sqrt{1-z^2}.
$$
Put $y=y_n$, $h=\max\delta_i=y-y_{n-1}$. Decreasing $\tanh x/x$
and concavity of $\tanh x$ give
$y\tanh(h)/h\le nz\le n\tanh(y/n)$, hence
$$
y\tanh(h)/h\le D_n\le n\sinh(y/n).
$$
Use continuity at zero. At fixed $r<1$, $h=O(1/n)$, so the long-run
difference recovers $y$ with deterministic error $O(n^{-2})$.
Take long records first. Refining a fixed finite sample amplifies sign noise.

**Control.** Redrawing the level on each retry weights admitted levels by
$q_i$. Then $z=r/[n-r^2(n^2-1)/(3n)]$, giving limiting delay
$r/(1-r^2/3)$ under refinement. For word 0001011, $r=7/8$, $y=1.354025$.
The same uninterrupted clock gives the following readings from 524288 reports
per stage. The exact long-run predictions follow from the independent sign
calculation. Finite samples illustrate the control and do not resolve the
small refinement error.

| Service | Mean difference in time units | Long-run prediction | Cumulative ticks |
|---|---:|---:|---:|
| One interval | 1.80201 | 1.80739 | 89816 |
| 16 intervals | 1.31489 | 1.35312 | 274567 |
| 16 with redraw | 1.17851 | 1.17642 | 459812 |

**2b · Scope.** This constructs an optical-length reading from a prescribed
local comparison. Per raw pair of traversals the tick rate is
$v/(\sum_i q_i^{-1}/n)$, which depends on the service. At fixed $n$ the
clock reads the relative instrument's lapse at $z$. No comparison identifies
that rate with the original endpoint lapse at $r$. No signal crosses a
demonstrated series of distinct spatial stations here. Physical interpretation
still requires independently matched propagation and clocks on those stations.

From the RER root run

    .venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skyflight.subdivide
    .venv/bin/python -B -m pytest -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/skyflight/test_subdivide.py

## A spatial comparison on separate copies

D can explicitly prepare the entire statistical ray. After each raw sign
move the restored stock to A for plus or C for minus by complete transfers.
Give the AC survey access only to that carrier. Its three axes return
$(0,0,r_i)$ since X and Y are fair on both locations and Z reproduces the
sign. The test checks all 17 levels and all four words using the contact
matrices. Thus the prescribed subdivisions really are collinear for this
measure-and-prepare interface. Retaining the preparation tag or intervening
with a sharp read on a coherent superposition would define a different
comparison. This extra preparation realizes settings of one detector,
without supplying physical separation or inferring a common rest frame.
