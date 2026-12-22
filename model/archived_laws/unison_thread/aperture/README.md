# What do the meters around a moving clock add?

**Observer 0 resolves two contributions to the calibrated field
cost on rings visited by the 344 clocks.** The electric reading
survives removing every gradient attributable to charge balance.
The loop reading uses two separate real trace meters. Neither
cost shows an excess near the paths over the comparison in the
[plan](PLAN.md). The observations support a field cost in the
sampled region. They leave open how much, if any, belongs to a
travelling body.

[Readings and intervals](results.json) · [Receiver checks](archive.py)
· [Loop extracts](loops/) · [Reader](read.py) · [Controls](test_aperture.py)

## 1 and 2b · Whose records?

Use the [same nine ordinary Thread settlements](../passage/PHASE.md)
and the [same selected hands](../passage/read.py) as the
[longitudinal cost test](../passage/WORK.md). This is a retrospective
test on those records. No guided routes, simulated substitute or
other sphere enters the comparison. For each full original run
the exporter checks all three file digests, rebuilds the commitments
and compares every delivered column at 0 and the last home, 1279
or 319. Both receivers verify their own seals. These copies count
once. The existing window contains the opening meters. The new
extract adds both real loop components on every corner of that
same window. The first 22 active labels are used at seal. Each
origin counts $\pi/(6\log3)$ per active write. Alignment follows
the registered comparisons.

On labels 2–22 mark the corners of each triangular home a selected
hand occupies before any of its contacts or at that write's close.
Stop after its release write, retaining all neutral crossings. Use
the union within each label. A corner shared by several hands or
visited twice counts once. These comparisons associate the opening
of a write with locations occupied **during** it, known after
the event. A marked ring can include seams outside the hand's own
triangle. Observer 0 uses the delivered reports of those homes.
This defines locality on the supplied screen. An independently
measured physical distance remains open.

## 2a · Two readings

| Sum over openings | L3-1563001, 127 paths | L2-1562001 to 1562008, 217 paths |
|---|---:|---:|
| Marked corner reports | 3,128 | 6,393 |
| Marked central circulation cost | 274.89 [153.61, 411.53] | 618.74 [438.14, 814.60] |
| All central circulation cost | 1,154.16 [895.57, 1,428.12] | 2,463.17 [2,088.61, 2,853.04] |
| All central electric cost | 1,707.10 [1,304.42, 2,125.77] | 3,484.26 [2,909.94, 4,074.55] |
| Marked loop potential | 1,133.89 [996.32, 1,271.46] | 2,416.33 [2,217.50, 2,615.15] |

Brackets give marginal intervals with the tail probability of
five standard normal errors on each side. The electric totals are
nested. The eight L2 starts contribute a direct sum across
independent runs. No single observer on one of those spheres
receives the other seven histories. Every individual start has
a positive lower endpoint for both marked costs. The smallest
electric lower endpoint, on 1562002, is 0.34. The intervals
describe instrumental uncertainty on these records, with no
family correction or estimate of how common this is.

**Electric reading.** Orient seams from lower to higher home, with
$+1$ at the lower end in the incidence $D$. Each column of $C$
counts the edges around a marked corner with sign from the traversal.
Then $DC=0$. Let $R$ be the orthogonal projector onto these columns,
computed afresh on each label. Coincident or neighbouring rings
share meter noise. We use the full $C^\top C$ to whiten their
circulations and independently orthogonalize the seam vectors
by QR. The squared readings agree within $7\times10^{-13}$.
A full set of corner rings has one redundant column on the sphere.

For the opening average $y$ of both endpoint reports, let $e$
denote the conditional central electric signal. The selected
electric cost in the [action units](../../unison_loom/ACTION.md#work-and-stability)
is $Q=\sum\|R e\|^2/12$. The central generator has squared norm
$1/6$ and the kinetic term uses half the squared norm. With
$d=\sum\operatorname{rank}R$, the exact ideal instrument law gives

$$
 T=\frac13\sum\|R y\|^2\ \sim\ \chi^2_d(4Q).
$$

The estimate is $(T-d)/4$. Invert the two noncentral tails for
the interval. For all circulation replace $R$ by the complement of
the [full gradient projector](../passage/WORK.md), and for all
central seams by the identity. The reading excludes a purely
gradient signal plus the specified noise. Arbitrary static
electric offsets could raise this cost. We use the absolute
meter zero and check it separately at the first opening.

**Potential.** The two recorded real traces $R_3,R_2$ give the
corner loss $L=1-(R_3+R_2)/5$. Weight it by $w=6/\deg(a)$ and
sum on the marked corners. The variance of this estimate is
$(6/25)\sum w^2$. The [per-level trace calibration](../../unison_loom/ACTION.md#which-round-trip-comparison-gives-the-potential)
selects this potential. The bulk of the test needs no calculation
of simulator links. Only the first-loop calibration reconstructs
a predicted trace from the first opening differences.

The quadratic electric cost is even under reversal of the
electric signal. Taking a loop to its inverse preserves both
real traces. Neither property guarantees invariance under
reversing only a subset of the physical transfers. These are
sums of terms in the supplied action convention. No SI scale,
time integral or division by physical volume enters. The central
meters leave the other components of the kinetic term unmeasured.

## Does a larger reading follow the path?

* The marked electric interval per orthogonal direction is
  [0.0491, 0.1316] on L3 and [0.0685, 0.1274] on L2. For the
  orthogonal remainder within circulation the intervals are
  [0.0633, 0.1084] and [0.0736, 0.1055]. They overlap on both
  panels. A sum over unmarked rings would reuse some marked
  seams and would give a different comparison.
* Divide each potential by its own sum of weights. Marked
  minus unmarked gives $-0.03525\pm0.01000$ on L3 and
  $-0.00479\pm0.00701$ on L2, with one standard error shown.
  Neither clears the planned threshold in either direction.

The marked and remaining sets can weight the early and late
labels differently as hands release. An equal ambient cost
remains viable. The experiment supplies no work balance for
an individual transfer. In particular it does not resolve the
[earlier entropy test](../entropy/README.md) on different
settlements. A link to a specific source, a change of surveyed
area at fixed volume and a universal clock or motion response
are still missing for a gravitational interpretation.

## Independence, blanks and replay

In the [native sampling rule](../../unison_shuttle/law.py)
the two Gaussian endpoint errors each have variance six. Their
average error has variance three and is independent of the
difference that drives the contacts. Priorities use separate
closing errors. The loop signals influence the update, while
the added detector errors do not. Conditional on the preparation,
contrasts and closing errors, the path mask and detector means
are fixed. The real loop errors and opening-average errors are
independent. Orthogonality to every gradient also makes the
projected electric errors independent of the previous longitudinal
gain and work errors under this Gaussian law. The full electric
total reuses those directions. The actual signals and the
settings need not be independent.

Use the union of marked corners over time once at the first
opening. The initial electric signal vanishes by preparation.
The initial loop generally has nonzero loss. Its calibration
subtracts the predicted pair of real traces using the measured
first contrasts. The two-sided chi-square probabilities for
the electric blank and loop residual are 0.230 and 0.417 on
L3, 0.479 and 0.823 on pooled L2. The smallest single-start
probability is 0.00804 for the loop residual on 1562005,
above the 0.005 flag. The controls add a circulation to the
blank, perturb the first trace calibration, reverse signs and
add a gradient to the reader inputs. They also retrace every
L3 hand from the raw appointment lists to check the mask.

From the repository root in the project environment

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.unison_thread.aperture
d=model/candidate_laws/unison_thread/aperture
work=$(mktemp -d)
python -m "$p.read" > "$work/results.json"
python -m pytest -q "$d"
```

To recheck full deliveries, use the complete original 156… runs
or regenerate them with the [passage instructions](../passage/REPLAY.md).
The exporter expects the directory with the phase manifest.
The reduced files alone cannot revalidate the later settlement.

```sh
python -m "$p.archive" ../runs/thread-passage-156 "$work/loops"
diff -qr "$work/loops" "$d/loops"
```
