# Hinge Ratio

**Archived on 24 December 2026.** No excitation that moves after release was shown on this law. See [the archive](../README.md#hinge).

[Plan](PLAN.md) · [Rule and independent execution](kernel.py) · [Agreement](agreement.py) · [Probe and return](PROBE.md) · [Correcting a false history](BOOKS.md) · [One local phase](PHASE.md) · [Steady contrast](STEADY.md) · [Timing a pulse](PATCH.md) · [One observer, 126 switches](FRONT.md) · [Checks](test_ratio.py) · [Scorecard](SCORECARD.md)

**A passing signal changes how much of a second signal crosses a home.** In [eighteen comparisons](PROBE.md) the second signal arrived unchanged at the home. More incident strength reduced its transmitted contrast each time. This dependence is a design choice. The test asks whether the records reveal it separately from interference and whether it predicts what comes back later. The final law remains open.

On a prepared clock, [home 63](FRONT.md) detects all 126 single switches and identifies 124 addresses from the first alarm. In a [rotated test](follow.json) the next comparison resolves the remaining two using a calibration from a smaller sphere. The control leaves twelve switches invisible through nine deliveries. Both results require the declared family of preparations. The clock reads delivery positions. Independent proper time remains open.

The [Hinge Pairs control](../hinge_pairs/README.md) fixes the transfer after repair. [Changing a stored repair](../hinge_pairs/CROSSING.md) changes the transfer, while a passing pulse cannot. Hinge Ratio changes one operation. It uses the home’s current squared packet strength to choose the relative weight of the lanes it retains. The measured effect has a local account on the screen. It gives no evidence yet for a gravitational coupling or a universal clock.

## 1 · What is changed?

Keep [Hinge settlement](../hinge/law.py), the [Pairs launch and routing](../hinge_pairs/kernel.py) and the [local delivery guards](../hinge/LOCAL_PROTOCOL.md). Opening signs are opposite across a contact. Visit corners in the chosen tree from leaves to root. A failed vote reverses the side to the parent. Every vote settles at $+1$. If $e_i$ says whether side $i$ reversed, launch $q_i=2+e_i+e_{i-1}$ in every lane of corner $i$. There are three external and $r=2+2\sum_i e_i$ internal lanes per corner. One pair turns between corners, the rest turn in place. The three external sends cross with their original signs and corner matching.

Work in normalized packet units. Let $P$ be the sum of all squares arriving at this home, including internal words. At launch $P_0=(3+r)\sum_i q_i^2$. Both scale alike when all amplitudes change unit. Give each external lane weight one. Require a common internal weight additive in contributions to the current square, nonnegative and equal to one at launch. On rational strengths this fixes $s=P/P_0$ by additivity. These three requirements are supplied. They do not follow from A1–A3.

For each corner independently take $w=(1,1,1,s,\ldots,s)$ and return

$$
R_s x=2w\,\frac{w^T x}{3+rs^2}-x.
$$

This reflection is the unique linear map at fixed weight fixing the chosen line and reversing every perpendicular input. The operation on the three corners together is nonlinear. It preserves $P$, so the reverse operation recovers the same weight. Undo signed transport first. With fixed repair records this inverts each packet step. Rescaling every launch and input by a common factor or permuting the local frame with its contact labels commutes with the reflection. The oriented turn must be transported with its order.

Each home uses one complete group at a time. Under fair ordered delivery its next outputs depend only on the preceding group and its retained comparisons. Induction gives schedule independence for this grouping. The supplied tree order and opening are separate. A group number is a local ordinal.

### Independent execution

The [six internal numbers](../hinge_pairs/MEMORY.md) still suffice. Write $U$ for the sum of external vectors, $K$ for previous minus next slot, $a,b$ for the two triples and $I=ra+Kb$. Set $a=q,b=0$ at launch. Then

$$
Z=\frac{2(U+sI)}{3+rs^2},\qquad (a',b')=(b,sZ-a).
$$

The external send along a lane with input $x$ is $Z-x$. This follows by applying the signed turn to $sZ$ copied over internal lanes minus the previous internal vector. The local execution uses all lanes and recomputes their square. The independent computation gathers by endpoint names and tracks $P$ from launch plus squared receipts minus squared sends at each transfer. Every internal and external word must agree. Each published digest reads the record in group, home, corner and lane order, with external lanes first. Write each reduced rational in lowercase hexadecimal as signed numerator, slash, positive denominator. Separate lanes by commas and end each corner with a newline.

## 2a and 2b · What can two homes agree on?

Each receives three signs. On lane $k$ use magnitudes $(a,b,c)$ in cyclic order starting at slot $k$. The sender's two shared corners come first. The reversal bit of the common side is $(a+b-c-2)/2$. The first reader rotated the lane index alone and failed when home 1 used lane 2 against home 0's lane 0. [A regression test](test_ratio.py) keeps the mismatch. Rotate both indices and the two recipients agree on the bit and the complementary signs.

The [64 preparations](agreement.json) exercise all five incident signs and a reversal at this tree contact. Under a uniform opening, reversing any one tree side before repair toggles just its repair bit and leaves the settled signs unchanged. Indeed the correction of a given set of failed votes on a tree is unique by leaf elimination. Changing a home frame flips every incident sign, preserving votes and corrections. On the five contacts of the two receiving stars the frame changes act transitively since the contacts form a tree. Thus each compatible pair of reports is equally frequent. The trial realizes that orbit from a single seed. It makes no frequency estimate from the sample of seeds.

With a reference of two independent uniform four-bit reports, conditioning on agreement leaves 64 equally probable pairs. For any compatible joint law its relative entropy to the reference equals its divergence from this conditional law plus $\log 4$. Including the joint comparison with positive weight therefore selects this law uniquely. Its two marginal costs vanish too. If the cover has only individual reports, requiring equality of the first private signs leaves 32 pairs with the very same marginals. If the independent reference instead doubles the weight of one private plus sign, conditioning gives that sign probability $2/3$ instead of $1/2$. This identifies a dependence on cover and reference. The physical A3 choice, full port response, refinement and quantum measurement remain open.

```sh
python -B -m model.candidate_laws.hinge_ratio.agreement
python -B -m pytest -q model/archived_laws/hinge_ratio
```
