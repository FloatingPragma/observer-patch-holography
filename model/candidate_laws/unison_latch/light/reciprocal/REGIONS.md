# A source must predict the difference between two surveys

**Observer 8 can check a proposed source without first resolving
a gravitational deflection.** On one family of settled Latch records,
enlarging the survey leaves an entropy response unchanged. The
[conserved load count](TRANSFER.md) predicts a strict decrease with
the usual ball weights. Changing the common reference probabilities
cannot fix this discrepancy. The test concerns one proposed
identification of the bulk entropy and stress.

[Opening and delivery](STATIONARITY.md) · [Report reader](regional.py) ·
[Results](regional.json) · [Finite error bound](Nested.lean) ·
[Reproduction](TRANSFER.md#reproduce)

## 2a · Which records constitute the region?

Use L1 202612929, the [40 fixed-histogram histories](reservoir.json.gz).
In each history 8 receives the agreed records after settlement.
Read each selected home's first active write through its closing
measurement. The clock reference is one free turn in that write.
Identifying the selected cuts as one spatial slice requires a
synchronization and geometry assumption.

Choose homes within angular radii 0.35, 0.40 and 0.58 radians about
8 on the [supplied shell](SKY.md). The sets are respectively
$\{8,11\}$, $\{4,8,11,12\}$ and $\{0,4,8,11,12,16\}$. The four-home
set is also the immediate neighbourhood including 8. The six-home
set ends just beyond 0 and 16 at 0.579395 radians. The next homes
enter at 0.598384. These are selected finite surveys. Their physical
volume and spatial interpretation remain open.

The single among five selected opening loads is at 9, 5, 21, 33 or
69. Its location is read from the first words. At each location
average over the same eight fair offer orientations at 63, 7 and 61.
Keep the rest of the preparation fixed. Write $a\to b$ for transferring
an infinitesimal probability from location $a$ to location $b$.
This changes the weighting of existing histories. It is not the
trajectory of an excitation. Use natural logarithms throughout.

## The part of the entropy visible in the words

At each radius the three contact words at every included home,
together with their incident offer orientations, determine and
are determined by two signs (63 and 61) and one of three classes,

$$A=\{9\},\quad B=\{5\},\quad C=\{21,33,69\}.$$

The reader checks both directions on all 40 cases. Let $p_A,p_B,p_C$
be their probabilities. This entropy is $H(p_A,p_B,p_C)+\ln4$.
Include the actual visits, offers, closes and twelve corner channels
per home and the record also distinguishes the third orientation.
The additive constant becomes $\ln8$ on this controlled panel.
The conditional opening weights give $(1,1,3)/5$. In particular
$5\to21$ changes the entropy by $\ln(p_B/p_C)=-\ln3$ per unit
probability. The [first contact alone](STATIONARITY.md) has zero
response along this direction.

At the four-home cut the exterior opening location has multiplicity
$1,1,3$ conditional on the three classes. The mean log multiplicity
has slope $+\ln3$. Its cancellation with the measured word entropy
is exact. It follows from the counting identity
$H(p)+\sum p_j\ln d_j=\ln5-D(p\Vert d/5)$ for $d=(1,1,3)$.
Interpreting this multiplicity as an edge dimension, and then as
an area at fixed volume, would require two additional identifications.
The [finite entropy convention](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean)
places the central Shannon term in the bulk.

## Two checks with the hands included

The table gives derivatives in nats per unit probability. Each pair
lists the four-home and six-home survey in that order.

| Reading | 9→5 | 5→21 | 9→21 |
| --- | ---: | ---: | ---: |
| Words and offer orientations | 0, 0 | −1.09861, −1.09861 | −1.09861, −1.09861 |
| Also contacts, real offers, closes and loops | 0, 0 | −1.09861, −1.09861 | −1.09861, −1.09861 |
| Also recorded settings and hand outcomes | 0, 0 | −0.82396, −0.82396 | −0.82396, −0.82396 |
| Conditional instrument forecast for the hand outcomes | −0.86207, −0.86207 | −0.05311, +0.02361 | −0.91518, −0.83846 |

For any reported value $x$ let $n_x$ count its occurrences in
the 40 cases. The first three rows use the exact ratio
$\prod_{o} n_{x(a,o)}/\prod_{o} n_{x(b,o)}$ over orientations $o$.
Its log divided by eight is the derivative for $a\to b$.
The recorded signs use common random streams across preparations.
Their multiplicities describe this panel only.

The last row keeps the actual premeasurement records. It uses
[the calibrated instrument](native.py) to compute the conditional
probabilities of all possible signs, with no new draws. The detector
settings agree with the predicted analysers. Every regional detector
that fires here is a singleton. The reader rejects a joint read
that would invalidate the product calculation. With $P_a(x,y)$
the resulting distribution of the panel and signs at location $a$,
and $P_*$ the uniform five-location mixture, the derivative is

$$-\sum_{x,y}(P_b-P_a)(x,y)\ln P_*(x,y).$$

Adding 0 and 16 contributes no new sign for A or B. At C it can
add a sign at 0. This matters enough to **reverse the sign** of
the conditional $5\to21$ prediction. The $9\to21$ prediction
stays negative at both radii. These are classical outcome entropies.
A quantum regional algebra can have different conditional entropies.

## 2b · A constraint independent of the reference

Take the proposed local source $Q_i$ equal to the closing vacancy
or double indicator plus retained strict receipts. No strict
receipt occurs anywhere inside these surveys. The following are
the means over the eight orientations. Homes 0, 4 and 8 give zero.

| Class | Home 11 | Home 12 | Home 16 |
| --- | ---: | ---: | ---: |
| A | 0 | 1 | 0 |
| B | 1/4 | 1/4 | 0 |
| C | 1/4 | 1 | 1/4 |

For the four-home survey alone, with weights $u$ at 11 and $v$ at
12 including a common conversion factor, the response to $5\to21$
is $3v/4$. The response to $9\to21$ is $u/4$. Both have the wrong
sign for the conditioned reference and nonnegative weights.
One could fit a different reference for the words and orientations
alone by imposing $u=4\ln(p_A/p_C)$ and $v=(4/3)\ln(p_B/p_C)$.
That would use the needed equality to set the reference.

Instead take $9\to5$ at **both** radii. For any common positive
location probabilities with fair orientations, the entropy
derivative is the same at the two radii. The added reports are
determined by the inner reports on A and B, including their
orientations for the real-valued panel. Their supports are
separate from C. This also proves equality for the hand forecast,
since neither added home reads a hand in A or B.

The load prediction is $(u-3v)/4$ at either radius. Write
$\Delta u,\Delta v$ for the changes of weights on enlarging the
survey. If $\Delta u\le\Delta v$ and $\Delta v>0$, the prediction
falls by at least $\Delta v/2$. For predicted responses $P,P'$
and entropy slopes $s,s'$ the [Lean bound](Nested.lean) is

$$
 |s-P|+|s'-P'|\ \ge\ \Delta v/2-|s'-s|.
$$

It applies to any weights with these two inequalities. In particular
use the [ball kernels of the spacetime paper](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2595).
At fixed radius $L$ the flat weight is $L/2-r^2/(2L)$. The static
positive curvature example uses
$(\cos Hr-\cos HL)/(H\sin HL)$ below the hemisphere. Each weight
increases with $L$ in its interior. Each is affine in $r^2$ or
$1-\cos Hr$, with the magnitude of its negative coefficient
decreasing with $L$. Home 11 is closer than 12, so the inequalities
follow with a common positive conversion. The reader uses
$r=2R\sin(a/2)$ or $\cos Hr=1-(HR)^2(1-\cos a)$ for shell angle
$a$, with the [return calibration](RETURN.md).

| Supplied chart | Four-home load prediction | Six-home load prediction |
| --- | ---: | ---: |
| Flat | −0.003189 | −0.014481 |
| Static patch | −0.003252 | −0.015101 |

These numbers precede any conversion to nats. A common scale
can make the gap arbitrarily small if unconstrained. It cannot
make both equations exact at positive scale.

## Consequence for the physical premise

A local count can be conserved and even carry the right opening
entropy derivative while failing the spatially weighted first law.
The same calculation applies to any site-independent single-load
score with positive vacancy price relative to a single on these
cuts. There are no doubles or strict terms inside to change it.

If this entropy and geometry are retained, the rest of the proposed
source must add an outer-minus-inner response of
$(3\Delta v-\Delta u)/4$ for $9\to5$. It must also reproduce the
other preparation contrasts with the same calibration. Alternatively
the physical region, entropy, work transport or allowed perturbations
could differ. A bound on finite resolution and on the small-ball
approximation would be needed for a continuum exclusion. The
[ten-frame implication](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2614)
also requires a fixed-volume area comparison and stationarity.
These records alone establish neither premise.

## Can the clock or its reset pay the difference?

[Regional work calculation](REGIONAL_WORK.md) ·
[Clock elimination](separate.py) · [Numerical certificate](separate.json) ·
[Quiet encounter](RECOIL_CONSTRAINT.md) · [Strict witness](WITNESS.md)

The clock can offset the change of radius in one comparison.
To remove even an unknown signed price of resetting it, put three
responses into a vector in this order,

1. $9\to5$ at 0.58.
2. $5\to21$ at 0.40.
3. $5\to21$ at 0.58.

Call the generator vectors before read and after reset $c,d$.
Check both calculations against the independently transported
[block columns](native.py) on all 40 histories. Take the cross
product $d\times c$ and divide by its last component to obtain $n$.
By construction $n$ cancels **any** fixed linear combination of
$c,d$ and the reset change $d-c$. Even allowing two unconstrained
clock terms is more freedom than a conserved single hand would have.

In the static patch $n\simeq(0.810985,0.353797,1)$. With each seam
shared equally between its endpoints and each corner shared among
its incident homes, the projections are as follows. Each source
still has its own units. The sign suffices.

| Column | Dot product with $n$ |
| --- | ---: |
| Conserved count | +0.012604 |
| Radial payment | +0.003075 |
| Electric kinetic score | +0.002089 |
| Change of loop potential | +0.000680 |
| Corrected field score | +0.002040 |
| Words and orientations | −1.487299 |
| Recorded panel including hand signs | −1.115474 |
| Conditional hand forecast | −0.694305 |

Every tested field or load column has positive projection. This
persists for the flat geometry and for direct midpoint and corner
placements. No sum with fixed nonnegative prices for these columns
and arbitrary signed linear clock prices can equal any of the three
entropy vectors at the conditioned reference. The argument retains
its force if physical accounting rules out simultaneous use of
overlapping terms.

For an entropy vector $s$, the largest absolute discrepancy among
the three components is at least $-n\cdot s/\|n\|_1$. The minimum
bound across the four conventions exceeds **0.32 nats** per unit
probability for the conditional instrument forecast and **0.51**
for the recorded outcomes. The direction was selected after
inspection. This is a linear consistency test on the archive.

The [calculation](separate.py) rounds each input to units of
$10^{-9}$ and uses integer products. It allows a componentwise
perturbation of $10^{-7}$ around each rounded contrast. It recomputes
the normal in the error argument. For tolerance $e$ the change of
each unnormalized normal component is bounded by
$2e(\|c\|_\infty+\|d\|_\infty+e)$. The dot product bound propagates
both this change and the change in each source or entropy column.
This is a numerical sensitivity check. There is no independent
claim of physical precision at that scale.

## Why adding more archived readings cannot by itself fix the sign

On these 40 equally weighted histories the premeasurement panel
already identifies each of the eight orientations in A and B,
even rounding the analogue channels to one decimal place. Each
such record occurs once. For **any deterministic refinement** of
that panel by further archived comparisons, these sixteen records
remain singletons. Every record in C still occurs at least once.

Consequently the $9\to5$ entropy slope remains zero and the
$5\to21$ slope at either radius is
$-\frac18\sum_o\ln n_{21,o}\le0$, where $n_{21,o}$ is the
multiplicity of the refined record at 21 and orientation $o$.
The normal has all positive coordinates. No such refinement can
match even one strictly positive price among the tested load or
field columns under the stated model. Separating every case
gives zero slope. That limit still misses a positive projection.

This last argument applies to the finite controlled panel. It
does not apply to a new ensemble of independent detector draws,
to discarding distinctions, or to unmeasured conditional quantum
entropy. For the calibrated entropy and unchanged sources, any
missing **work** contribution must have negative projection at
least as large in magnitude as the stated deficit. Any missing
**entropy** contribution instead needs a positive projection.
An independent identification of the interior observables would
decide which inference is appropriate. Choosing the missing term
by this equation alone would reproduce the target by definition.

Run the joint check from the repository root.

    python -m model.candidate_laws.unison_latch.light.reciprocal.separate

## Which of these readings could two homes actually recover?

**One extra bit at 11 distinguishes a change at the exterior contact
between 9 and 37.** This gives a positive check on which comparisons
the small region can supply, independently of whether the field
scores serve as gravity sources. Use the [two-home reader](sufficient.py)
on the [same archive](sufficient.json), first active write, with
the same matched inputs.

Start with the six words at 8 and 11 and the two offer orientations
at contacts 63 and 61. This gives twelve distinct records. The
two orientations at contact 7 occur equally often in each class,
so no function of those twelve records can recover the orientation
at 7 in more than half the cases. The predicted corrected field
score differs by up to 0.00047446 within a class over the tested
radii, allocations and charts. The count and both hand scores
already agree within classes.

At 11 read one more number, the close at its third appointment,
68 with 10. That contact has word 10 or 40, hence zero gain
throughout. Contacts 7 and 68 share corner 18. At opening the
loop gradient at 68 depends on the incoming turns around its two
corners. The turn at 7 changes with orientation. Moving the single
while holding the offers fixed leaves those opening turns unchanged.

For each pair of orientations at 63 and 61, use the two closes
from the single at 9 to set a midpoint and label its two sides
by the orientation at 7. Compare the actual close to this midpoint
and keep only the side. On the 32 remaining cases the bit predicts
the recorded sign of the offer difference at 7 every time.
The nearest close lies 0.0017654 from the threshold. The bit
is minimal for this distinction relative to the twelve records.

Build the table of predicted regional scores using only positions
9, 5 and 21. The extra bit gives 24 distinct keys. All 16 cases
at 33 and 69 reproduce the full calculations at both radii,
for both charts and both score placements. Thus for any reweighting
of these 40 histories the mean of each tested score is a fixed
linear function of the probabilities of the 24 two-home records.
A change invisible to those probabilities cannot alter the mean.
In particular loss of the distinction between 21, 33 and 69
cannot explain the failed source comparison.

The exterior sign is an actual measured target. The cost functions
are calculations on the calibrated records. The selection of 68
used the archive. The comparisons reuse the same unordered offers
and noise and the thresholds belong to this preparation. This test
does not establish a signal speed, general field tomography or
sufficiency for the physical stress of a continuum ball.

    python -m model.candidate_laws.unison_latch.light.reciprocal.sufficient
