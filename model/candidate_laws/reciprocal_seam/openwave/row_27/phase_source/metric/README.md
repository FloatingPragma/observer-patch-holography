# What can a clock see while the neutral source is parked?

The [two stationary preparations](../stationary/readings.json) differ
in measured odd exchange energy by **0.9620856482**. Reversing the
source phase leaves both exterior clocks unchanged. Removing the source
slows one hand and speeds up the other. A common electrical increment
predicts both readings.

[Counts and signals](readings.json) · [Acquisition](measure.py) ·
[Independent checks](test_metric.py)

## Change work while preserving regional spectra

On the fully enrolled Level 4 sphere put colours 1, 2, 3 at 256, 768,
1024 and a weak lower at 512. Call this word $L$. Exchanging 512 and 768
gives $R$ with a write of $+4$ thirds. Prepare each word with its own
minimum Gauss field and c5 transverse vacuum. The reflection exchanging
512 and 768, and 256 and 1024, preserves the charge geometry. Both
electric squared norms are 4.1744927566. Their superposition therefore
retains its relative phase while c2 runs with matter held.

Use relative phase $\theta$ on $R$ and visibility $v$. Prepare visibility
one coherently, or mix opposite phases in proportions $(1+v)/2$ and
$(1-v)/2$. The physical dressed swap has vacuum overlap
$F=\exp(-\|d\|^2/2)$ for transverse displacement $d$. The two material
quadratures have means $X=vF\cos\theta$, $Y=vF\sin\theta$. Independent
binary banks resolve these means at four phases and $v=1,1/2$.
The odd exchange probability is $(1-X)/2$. At $\theta=\pi/2$ its
derivative is $Y/2$, giving **0.2405214** at half visibility.
All other material terms have phase-independent means since no other
one-contact exchange connects these two words.

The dressed two-word reader has eigenvalues $(1\pm vF)/2$ throughout.
More generally the phase is implemented by the colour-2 projector at
512, a local charge-preserving diagonal operation. On a fixed regional
algebra containing that operation the restriction changes by unitary
conjugation. On a disjoint algebra the restriction is constant. In
either case all entropy derivatives vanish, including at half visibility.
For a faithful reference at the point of differentiation the modular
derivative vanishes as well, by the entropy first law.

Consequently a nonzero fixed multiple of this exchange-work slope
cannot be that regional entropy slope. This tests [G2](../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
only where the work is proposed as the full weighted stress on that
variation. An odd-only reader, a separately chosen modular reference,
other stress contributions or moving regions need their own test.
For a superposition over several vacancies the same entropy argument
works on an algebra containing the whole source pattern projector.
No assertion about arbitrary cuts of that larger source is needed.

## Compare two marks without driving the source

Use fresh copies. Add a negative single split between 13 and 15,
with an upper neutral single at the other end. Three colours balance
the charge, either at 5, 10, 62 or at 1, 2, 62. All other sites outside
the source and clock are vacant. Use the minimum dressing in each
joint branch. Reflection fixes both clock ends and preserves both
compensating charge patterns. The source costs stay equal separately
for each clock arm. The colour at 62 can travel to face 429, circulate
and reverse its approach. The checked path avoids the source and other
clock sites. The tour holds the field step and restores all stocks.
It leaves a unit loop. Send its opposite 24 comparisons later.
Face 9 records the two signed arrivals at 6 and 30 on the c3/c6 clock.

Read the clock on independent copies at each mark, reversing both
pulses together in a second bank. For clock minima $A,B$ including
the source, the signed phase slope is
$r=(\|A\|^2-\|B\|^2)/108=-3(A_e+B_e)/108$, where $e$ is 13 to 15.
The last equality follows by orthogonality of the minimum to every
circulation, including the residual of a $+3$ swap. Thus two static
electric readings forecast the interval independently of the phase
counters. With the two arms separately dressed, the normalized
off-diagonal fringe is
$F_c\exp(i n r+2i d_c\cdot\operatorname{Im}a_n)$ for clock overlap
$F_c$, exchange displacement $d_c$ and coherent pulse amplitude $a_n$.
The product over opposite pulse signs cancels the last phase.
Half the change of argument gives the elapsed signed phase on the
calibrated first branch.

| Balancing colours | Source absent | Positive sign | Negative sign | Absolute rate ratio |
|---|---:|---:|---:|---:|
| 5, 10, 62 | −0.583853 | −0.558081 | −0.558081 | 0.95586 |
| 1, 2, 62 | 0.172376 | 0.198148 | 0.198148 | 1.14951 |

Entries show predicted radians except for the last column.
The [same sampler bound](../../pentagon_light/proper_frequency/README.md)
covers the predictions with simultaneous 99% intervals of width below
$0.000005$ radians. It covers simulated count noise at $2^{46}$ trials
per binary mean. Preparations, c4 calibration and detector gains are
supplied. The run uses release `20261203-electric-seams-v1`, seed
2026120113, manifest SHA-256
`dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`.

The phase null holds even beyond these two instruments. While the two
source labels remain untouched, every external receiver traces over
orthogonal source words. All terms depending on their relative phase
vanish. The two clock changes relative to empty have opposite fractional
signs, excluding a single common rate factor as their sole explanation.
A source gate can expose phase through scattering. The comparison leaves
the proper metric of that interacting source open.

From the RER root with the Collider and Level 4 archive available, run

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.metric.measure --verify
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_27/phase_source/metric
~~~
