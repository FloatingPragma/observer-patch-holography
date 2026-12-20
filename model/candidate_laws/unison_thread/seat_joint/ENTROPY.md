# Does the entropy balance survive one more observed answer?

**It fails for the enlarged record.** Two settings of the same
offer can change the entropy of a later sign with the proposed
area, transfer and closing meters fixed. This singles out a
missing physical premise. Which observations determine the
entropy and area of the same region?

[Eight reports](BALANCE.md) · [Probability calculation](extension.json)
· [Phase variation](variation.json) · [Finite identities](Extended.lean)

## 1 · Counting an extended register

Let W be 105's final load word on 3, C the winner there, and Z
the sign at 110 on 4 with a separate symbol for no activation.
The observer compares W and Z on the delivered journal. Count
the completions C. In the uniform eight-mask preparation,
$P(W=40)=2/8$ and $P(W=12)=1/8$.

For word 40 the two directions each give both sign outcomes in
the [fresh data](PHASE.md). That is four possible triples.
For 12 the hand at 110 does not fire. Its third word on 4 is 0.
There is just one triple. A uniform stock of possible triples
would require the ratio of the two word probabilities to be
4, contradicting the actual ratio 2. This obstruction uses no
fitted sign probability. The two classes alone give a relative
entropy deficit of at least
$(3/8)D_{\rm KL}(\mathrm{Ber}(2/3)\parallel\mathrm{Ber}(4/5))=0.01827$
nats. Apply the chain rule after conditioning on these two words.

[Pulling the detector back](extension.py) through the eight
measured protocols gives the following conditional probabilities
at the supplied detector calibration. All signs are covered
during that calculation.

| W | P(positive at 110 given W) | Winner completions per observed answer |
|---|---:|---:|
| 0 | 0.05862 | 2 |
| 40 | 0.05595 | 2 |
| 10 | 0.05862 | 1 |
| 12 | No activation | 1 |
| 28 | 0.19917 | 1 |
| 30 | 0.04413 | 1 |

Under these probabilities there are 15 joint reports. The deficit
of $S(W,Z)+K$ below $\ln15$ is 0.40599 nats. Changing f by
mixing the fixed equal and unequal masks uniformly within each
group gives derivative −0.006403 nats per unit f at 1/2,
the difference of the groups' mean conditional sign entropies.
That is a calculation for these eight fixed protocols. It does
not average a varying phase by one representative per interval.

## 2a · Can the added reading change at fixed area?

Use the [ten settings](PHASE_PLAN.md) as a retrospective test.
In the eight-mask preparation keep all choices uniformly random.
Only in the mask 4 slot, replace its phase by −π/8 with probability
$1-t$ or −5π/8 with probability t. Both keep the same winner.
This is a mixture of actual prepared histories. The original
positive phase in mask 0 remains unchanged. No averaging of
simulator amplitudes across preparations is used.

The three positive-sign counts at 110 are 10, 3 and 23 out of
128 for the original, low and high settings. Write their
probabilities as $p_0,p_l,p_h$. The sign rate conditional on
word 40 becomes $p(t)=(p_0+(1-t)p_l+tp_h)/2$. The word still
has probability 1/4. Therefore at $t=1/2$

$$
 \frac{d S(W,Z)}{dt}=\frac{p_h-p_l}{8}\ln\frac{1-p(t)}{p(t)} .
$$

The [registered forecast](prediction.json) gives **+0.04993
nats per unit t**. Simultaneous 99.5% exact binomial intervals
for each of the ten rates give a conservative 95% interval
**[+0.00123, +0.11713]** for this slope. The lower high-rate
bound exceeds the upper low-rate bound and the upper p bound
is 0.17944. The pair was selected after inspecting the panel.
The two-sided Fisher probability is 0.0000382 and the Bonferroni
bound over all 45 pairs is 0.00172. This accounts for pair
selection on the chosen detector.

All three settings preserve the original contact loads, winning
direction within each mask, edge gains and meter response. The
[statistical survey](BALANCE.md) reads the two earlier choices
at 107. They too remain fixed. Interleaving these protocols
cannot alter any area or volume inferred only from those earlier
marginals. In the fixed-mask experiment this statement is about
the **inputs** to a proposed survey. It does not import the
calibrated q and k of the separate interval experiment.
For this variation such a geometry has zero derivative while
the enlarged entropy changes. No constant positive area price
can close their stationarity equation if this change is admitted.

## 2b · Which finite implication survives?

Let $d_w$ count the winner completions of word w. A fixed
conditional reference $r(z\mid w)$ supplied by the detector
model gives $p_*(w,z)=d_w r(z\mid w)/8$. Require a normalized
reference and positive probabilities on its support. Then

$$
 S(W,Z)+E\ln d_W-E[-\ln r(Z\mid W)]
 =\ln8-D_{\rm KL}(p\parallel p_*).
$$

[Lean](Extended.lean) proves the finite identity and upper bound.
For the phase mixture fix r at the midpoint before varying t.
The change of the reference surprise equals the change of
entropy plus $D_{\rm KL}(\mathrm{Ber}(p(t))\parallel
\mathrm{Ber}(p(1/2)))/4$. The [calculation](variation.py)
checks this at five mixture weights. The first changes then agree.

This is the finite relative entropy step of the [spacetime
paper](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex).
The extra term uses the detector's reference probabilities.
Calling it a physical stress, a change of area or a gravitational
source needs another implication. In particular the term varies
here while the central transfer and its squared meter stay fixed.
A gravity test needs a separate reading of geometry or a derivation
that fixes the accessible region and which variations apply.
