# One source, two readings at home 12

**The same electrical intervention changes the first movement of a
released probe and the signed reading of a hand held at home 12.**
The two readings come from separate continuations of matching records.
In the stationary experiment the usual free turn and a change in the
order of three pulses explain the sign bias. The measurements leave
room for a small change in clock rate.

[Overview](README.md) · [Plan](PAIRED_PLAN.md) · [Preparation](paired_run.py) ·
[Receipts](paired_view/manifest.json) · [Reader](paired.py) ·
[Results](paired.json) · [Replay](REPLAY.md)

## 1 · Which histories match

The [Thread law](../law.py) ran to consent on 1,440 controlled L1 spheres
using the Collider service. A second execution checked each history under
a late legal order. Receivers 0, 4, 12, 13, 15 and 79 agreed on the active
records at their seals. The [saved windows](paired_view/records.npz)
retain contact words, openings and signs for the first three writes
and loop and closing readings for the first two. The manifest records the
full history digests. The analysis uses measurements delivered to 12.

On the ring 0, 4, 8, 12, 16 the source prepares loads $1-s,1+s$ at
0 and 4. Their first exchange leaves two singles. Its gain at 0 is
$s=\pm1$ or zero for the blank. Home 12 holds excess $q=\pm1$
(a double or a vacancy) and 13 holds the opposite excess through close 2. All other homes begin
single. Ballot ranks, pulse bands, offer directions and closing error
bands are laboratory conditions. The plan cycles through both probe
signs and six permutations of the narrow errors at 12.

On each of 384 starts we ran the two signed sources and the blank
with a stationary hand, giving 1,152 histories. For the first twelve
starts we also ran all eight directions of the three fresh comparisons
at 12 for each source setting, giving 288 releases. Every release and
its stationary counterpart match through close 2, including the hand
read masks. The third pulse magnitudes at 12 agree. The choices of
offer directions on write 3 distinguish the two experiments.

## 2a · What the source changes

Let $C_s$ denote the first closing reading on 0–4. With matched errors,
$[(C_{-1}^2+C_{+1}^2)/2-C_0^2]/12=1/12$ within $4.1\times10^{-16}$.
This is a paired electrical cost. At the second close the changes
on 12's three seams follow from its recorded ring impulse within
$3.1\times10^{-16}$. The [priority rule](../../unison_shuttle/law.py)
ranks the three outward readings multiplied by $q$, largest first.
On write 3 the signed source gives **8, 15, 16** for $qs>0$ and
**16, 15, 8** for $qs<0$.

### Release

Hold 13 through the third write. Record the first neighbour to receive
12's excess, or a miss if the excess stays. Each row gives the counts
for **each** applicable choice of $q,s$, with six error permutations
and eight equally weighted offer directions. They are a finite
comparison over settings sharing draws.

| Setting | Toward 8 | Toward 16 | Toward 15 | Stays | Toward either ring neighbour |
|---|---:|---:|---:|---:|---:|
| Blank | 14 | 14 | 14 | 6 | 28/48 |
| $qs>0$ | 24 | 6 | 12 | 6 | 30/48 |
| $qs<0$ | 6 | 24 | 12 | 6 | 30/48 |

A first acceptable offer wins. With three independent fair directions
the ranks receive weights $4,2,1$ out of eight, with one miss. Putting
the two ring neighbours first and last explains the increase for both
signs. The [steering calculation](ANALYTIC.md) gives the mechanism.

### Stationary hand

Let 13 pass its excess to 15. The even split at 12–15 cancels both
deviations and keeps the original hand at 12. Its first signed reading
occurs at close 3. Each active write advances 12's modular reference
by $\pi/(6\log 3)$. The calculation uses the [free turn](../../unison_spindle/law.py)
followed at each write by three [port rotations](../../chime/ports.py)
in measured order. At 12 the angle is the opening difference divided
by $\sqrt{12}$, reversing sign when 12 is the higher endpoint. The
initial angles have magnitude below $10^{-6}$. The next two sets lie
within 0.01 radian of $q\pi/4$ and $q\pi/2$ respectively.

Across a source triple the angles agree and the first two orders agree.
The final rotations generally fail to commute. Their order alone can
change the chance of a positive reading. The separate [fixed order
control](clock/README.md) kept this order unchanged and found invariant
probabilities with a measurable electrical response.

**Uniform prediction at the ordinary turn.** For matched pulse magnitudes
and the two final orders above, the probability of a positive reading
for $s=-1$ exceeds that for $s=+1$ by at least **0.0499** throughout
the prepared bands. The [interval calculation](angle_bound.py) covers
both probe signs, all six orders on write 2 and 64 boxes per combination.
It evaluates the rotations at box centres with 112-bit ball arithmetic.
Each pulse generator has norm one. A change of angle $d$ moves a
normalized vector by at most $|d|$ and changes a sharp probability
by at most that distance. Unitarity lets the individual errors add.
For the two probabilities together the allowance is
$2(6\times0.005+3\times10^{-6})$. The [bounds](bounds.json) include
that allowance. This prediction depends on the stated gates, hand
lineage and orders.

## The registered sign test

For each start the sign of the **sum** of the two first openings on
0–4 selected one signed source for scoring. This sum agrees across
the three preparations. With independent Gaussian errors it is fair
in sign and independent of the difference, even after restricting the
difference to the prepared band. The hand uses a separate random stream.
The selector never enters the hand forecast.

Assume independent starts and a null under which both source orientations
have the same sign distribution for each preparation, with assignment
independent of the potential signs. The sign may depend on the probe,
the apparatus and the common paired cost. Under this null agreement with
$-s$ has probability one half. **261 of 384** signs agreed, giving
a one-sided binomial tail of $7.89\times10^{-13}$. A model giving the
selector itself an effect on the hand would need a separate test.

| Assigned source | Trials | Positive signs | Predicted | Standard deviation |
|---|---:|---:|---:|---:|
| −1 | 195 | 112 | 104.86 | 6.90 |
| +1 | 189 | 40 | 44.66 | 5.63 |
| Combined | 384 | 152 | 149.52 | 8.91 |

Conditional on the pulse histories, the ordered prediction beats a
forecast using the blank's order with the same pulses by **33.98**
in log likelihood. The registered threshold was $\log 1000$.

As a paired control, the two signed arms use the same third hand draw.
Of 384 pairs, 180 are both negative, 81 both positive and 123 positive
only for $s=-1$. None is positive only for $s=+1$. The blank uses
draw one because the earlier source reads are absent. These controls
reuse the same starts. [Independent checks](test_paired.py) trace the
detector backwards and verify activation, matching and movement counts.

## 2b · How much can the hand tell us about time?

Allow a single multiplier $b\in[0,2]$ on **only the third free turn**,
keeping the actual ordered pulses. Given independent calibrated hand
draws, the ratio $L(1)/L(b)$ has expectation at most one under $b$.
Excluding $b$ when that ratio exceeds 1,000 gives at least 99.9%
coverage for a true common multiplier in this family. The [reader](paired.py)
bounds each probability derivative in magnitude by three and keeps
uncertain boundary intervals. The resulting outer confidence set is
**[0.77430, 1.44228]** rounded outward. It excludes a missing final
turn and admits 0.8. [Checks](test_angles.py) verify the interval scan
and the port matrices.

The [four-station comparison](../signal_clock/TETRA.md) on a different
L3 history requires a clock spread of at least $172/171$ under exact
reciprocal flight. At this scale the total variation distance between
the 384-sign distributions for $b=1$ and $172/171$ is at most **0.0785**.
For one turn the extreme eigenphases differ by
$w=(\pi/6)(\lambda_{\max}-\lambda_{\min})/171$. The overlap of the
two possible hands has magnitude at least $\cos(w/2)$. Multiplying
the overlaps gives the bound $\sqrt{1-\cos(w/2)^{768}}$ on the
difference of probabilities of any sign test. The separate
[rate analysis](../signal_clock/RATE.md) tests a decrease to $170/171$
over 171 writes at two homes on the ordinary L3 history.

The spread compares several clock maps. The multiplier here describes
a single kind of local rotation. Neither calibrates the other. The
shared records establish which transfer and sign the observers can
compare. A gravity inference still needs the link from this electrical
source to active mass, independent distances and a comparison of elapsed
proper times or free motion that separates gravity from ordering.
