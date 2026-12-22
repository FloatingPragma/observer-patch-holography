# Can the first write serve as a quiet reference?

**The first and later comparisons have different support, even
after removing every clock label.** On 14 ordinary settled Latch
histories, home 8's own three contact readings separate all 14
initial writes from all 246 later ones. With a few additional
offers from its inbox, one close suffices for a proof in the
ideal continuous model. The proposed vacuum comparison of
[six angular averages](VACUUM.md) cannot extend unchanged to
that larger register.

[Reader](opening_label.py) · [All residuals](opening_label.json) ·
[Controls](test_source.py) · [Same-write comparison](SKY_SOURCE.md)

## 1 and 2a · Hide the clock label

Use the [same 12 L1 and two L2 histories](SKY_FLUX.md) on 80 and
320 homes. Receiver 8 reads the reports after delivery. Match
offers and closes by active origin write, then present a single
such group with its index hidden. Keep the seam addresses. Neither
test reads the load, word, earlier history, initial condition,
hand, clock index or random seed.

For a lower and higher address offer $l,h$ put $a=(l+h)/2$ and
$d=(l-h)/2$. Try each transfer $f=-1,0,1$. At a first opening the
[close](TRANSFER.md) has the form

$$
 c_e=f_e+a_e\sqrt{1+(1-f_e^2)/(a_e^2+d_e^2)}-G_e/3 .
$$

The force $G$ is a sum of oriented ring circulations, so its signed
sum on the three seams at 8 vanishes. Subtract the first two
terms from the measured close on each incident seam and take
the signed sum, positive for 8 at the lower end. Minimize the
absolute value over 27 triples. This test is local. Test it on
all writes, including the last active write before consent.

For a second test keep just the close on 8–11. Read the offer
pairs on the two rings touching that seam. They share only this
seam, giving eleven pairs on both meshes. Under the first-write
hypothesis these offers determine the entrance links through
the [port pulses](../../../chime/ports.py) with angles

$$
 \theta_e=d_e\sqrt{(1+1/(a_e^2+d_e^2))/3}.
$$

Compute $G_e$ with the [loop derivative](../../../unison_loom/reader.py)
and test the three possible closes at that one seam. The reader
masks every unrelated pair. The [control](test_source.py)
replaces unrelated offers by missing numbers and then corrupts
the retained close.

| Test | Largest initial residual | Smallest later residual | Closest later comparison |
| --- | ---: | ---: | --- |
| Three pairs and three closes | below 1.2 × 10⁻¹⁵ | 0.000034039 | 202612912, write 47 |
| Eleven pairs and one close | below 5 × 10⁻¹⁶ | 0.000219661 | 202612912, write 42 |

A threshold of $10^{-6}$ separates these archived numbers. This
retrospective margin does not bound the effect of additional
detector noise or a change in digital precision.

## Why one close distinguishes the reference

The [repair](../../law.py) initializes the links using the first
offers. In every later active write the link for the force is
already fixed by the past. Condition on a past reaching such a
write. The priority has already been set. On each fixed assignment
of signs for the fresh offer differences, the load transfers are
fixed. In particular varying the current offer magnitudes on a
different seam cannot change the actual close on 8–11.

The force predicted by the first-opening formula does change.
Choose another seam in just one of the two rings. As a function
of the fresh pairs on a fixed sign domain the predicted close for
each candidate gain is real analytic. To see that it is nonconstant,
let the other differences approach zero with their averages set
to one. Only the selected link turns. For that ring of length $n$
its contribution to $G_e$ is $\pm(6/n)\sin\theta$ since the port
has one positive triplet and one negative doublet direction.
The other ring contributes zero. The actual later close has no
dependence on this selected pair. The limiting argument works
from either side of every fixed sign.

The zero set of each nontrivial real analytic difference has
Lebesgue measure zero. The fresh errors have a density. The
union over the three guesses, finitely many sign patterns and
countably many later writes still has probability zero. This
proves separation almost surely by the second test under the
ideal law. The three-pair test alone has no such claim here.

## Which first law can use these readings?

Let $P$ be the first-opening law and $Q$ a later-opening law.
The binary question whether the initial formula fits has
probability one under $P$ and zero under $Q$. A mixture moving
weight $\epsilon$ from the first to the second gives this
binary register entropy

$$
 -(1-\epsilon)\log(1-\epsilon)-\epsilon\log\epsilon .
$$

Its right slope at zero diverges. Relative entropy of $Q$ to
$P$ is infinite already on this binary test. A displacement
with finite relative entropy on a common quantum reference
measured by one common instrument cannot yield that pair of output laws.
Indeed an outcome of probability zero on the reference must
remain null for any preparation supported there. If a separate
controller is allowed to know the write, the comparison no
longer tests the same instrument acting only on the field.

The enlarged comparison includes the raw offers required by
the test. The six projected averages alone still have common
Gaussian support. Nor is this an obstruction to comparing
preparations at a [matched first write](SKY_SOURCE.md), where
all five placements already have positive reference weight.

## A useful one-sided implication

An observer need not identify the entropy of a detector with
the entropy of a ball. It suffices to measure a quantity that
determines the appropriate modular pairing for the **same**
ball and admissible source. For example the [direct coherent
comparison](VACUUM.md) bounds that pairing below, even though
its meter captures only part of it.

Suppose the physical volume stays fixed, $S+\eta A$ has a common
ceiling, $\eta>0$, and the reference falls short of the ceiling
by at most $\delta$. Then for each admitted change

$$
 \eta(A_0-A_\epsilon)\ge S_\epsilon-S_0-\delta .
$$

[Finite implication](Source.lean). With saturation, finite right
derivatives, and the *separate* coherent mixture assumptions
this would imply $-A'_+\ge 5|m|^2/(18\eta)$ for the quartic
reading. A one-sided variation alone gives only the inequality.
For equality it suffices that the ceiling slack be $o(\epsilon)$,
or that the [two-sided fixed-volume hypotheses](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean)
hold. A faithful finite stock with slack equal to classical
relative entropy has quadratic slack along a linear probability
variation, by $\log x\le x-1$. The singular label above fails
that premise.

The common volume, physical stock, instrument, reference and
area calibration are still to be proved. This distinction matters
when applying [Jacobson's first-order argument](https://arxiv.org/abs/1505.04753)
or the [OPH tensor implication](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2614).
