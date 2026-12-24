# Which Janus entropy could gravitate?

**Home 1 can count how many different replies would have given the same
comparison.** With two replies it can check the finite OPH entropy bound
exactly. With three it can measure a nonzero exchange between entropy
and the number of completions. An equally accessible comparison reverses
the sign, and keeping the earlier reply removes the first-order signal
in the two-reply test. A physical region must determine what the observer
has access to before this calculation can predict an area.

[Scorecard](SCORECARD.md) · [All native views and the OW-26 test](GRAVITY.md) · [Measurements](records/entropy/results.json) · [Counting code](entropy/check.py) · [Lean proof](entropy/Balance.lean) · [Replay](#replay)

## What arrived

**2a · Preparation.** On 20 homes with seed 321, use the mixed schedule
(`order=2`, scheduler seed 509). Read three pages with fixed questions. A is home 0's first reply to 1. B and C are home 1's
first and second replies, to 3 and 6. Their requests are respectively
1, 1 and 0. Each page gives two signs $(x,y)$ and their product $w$.
Use the authors' stored sign convention. Feed all $12^3$ triples of
private poles into the [actual repair](law.py) for each ordered pair
of opening directions at homes 0 and 1. Keep every other input fixed.

**2b · Agreement.** In all **8,640 settled runs**, home 1's first seal
at its own v4 and home 19's final book at its own v9 yield identical
triples. Every final book contains the same seal of home 1. They use
[local versions and the supplied hand](SPEC.md#observer-versions).
The experiment varies preparations across runs. It measures neither
elapsed time between runs nor gravitational time dilation.

The receipts list every public triple in the order of the pole settings
for openings [00](records/entropy/00.json), [11](records/entropy/11.json),
[12](records/entropy/12.json), [21](records/entropy/21.json) and
[22](records/entropy/22.json). Multiplicity in this list counts trials.
For probabilities, weight each pole by the specified
[Janus projection](MEASUREMENTS.md#the-full-page), with independent
draws at the three slots. The verifier sums integer coefficients of
$1,\sqrt5$ with denominator $40^3$. The external choice of openings
is a preparation. The observer needs only the delivered pages for the
comparisons. No outcome was rejected. The same receipts support two
experiments with different mixtures.

## Two replies and the combinatorial hierarchy

**Can seven comparisons exhaust the information in sixteen possibilities?**
The [first subset comparisons](hierarchy/README.md#a-single-rule-for-the-reader)
on the pair A,B retain the parities of the four sign types. The fourth
parity follows from the other three. The subset version is an invertible
binary change of coordinates. Here an equal pair gives the zero label
and an unequal pair gives its unordered types. These are seven possible
labels including zero, distinct from the seven independent columns of
the next hierarchy level. This is a comparison of two specified pages,
a follow-up analysis of the same runs.

In the four openings 11,12,21,22 the initial directions are aligned or
opposite to the requests. They fix the first verdict at each home.
Each verdict permits two equally weighted orientations by pole reversal.
Sum over C. Give the openings probabilities
$((1+r),(1-r),(1-r),(1+r))/4$ for $-1<r<1$. The resulting mass of
every ordered pair is $(1+r w_A w_B)/16$. At $r=0$ all sixteen are
equally probable. The ordinary preparation also gives this marginal for
the two first replies conditional on these requests. This comparison
survives any antipodally symmetric pole weights.
Let $E$ mean equality of both reports, so $\Pr(E)=(1+r)/4$.

For a summary $i$, write $d_i$ for the number of possible ordered pairs
with that summary, $p_i$ for its probability and $\Omega=\sum_i p_i\ln d_i$
for the paper's **openness**. Logs are natural unless bits are specified.
The [finite record bound, proposition `prop:finite-record-bound`](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2248-L2264)
gives

$$
 H(p)+\Omega=\ln16-D_{\rm KL}(p\Vert d/16).
$$

At the reference, parity leaves four completions on equality and two
for each of six other labels. Thus $H=2.75$ bits and $\Omega=1.25$
bits. The gap is exactly zero. The table shows derivatives at $r=0$
in nats per unit change in the preparation.

| What is retained | Completions per label | $H'$ | $\Omega'$ |
|---|---|---:|---:|
| Subset parities | one 4, six 2 | $-\ln2/4$ | $+\ln2/4$ |
| Equality alone | 4 or 12 | $+\ln3/4$ | $-\ln3/4$ |
| Parities and B | one for each ordered pair | 0 | 0 |

For instance $\Omega_{\rm parity}=(1+\Pr(E))\ln2$ and
$\Omega_{\rm equal}=\ln12-\Pr(E)\ln3$. All three reach the ceiling at
zero. **Their predictions for the sign of any area response differ.**

The last line matters for an observer. **Home 1 already wrote B at v1.**
With B, the subset parities determine A uniquely. Before the seal the
uncertainty about A conditional on B is
$\ln2+h((1+r)/2)$, where $h$ is binary entropy in nats. The v4 receipt
removes that uncertainty. At the reference the gain is two bits and its
derivative is zero. Keeping all of home 1's earlier replies gives the
same result here, since these later replies supply no further opening
information about A given B. An observer can study the first two
summaries without erasing its journal. Calling either one the entropy of
its physical region requires an independent restriction on the accessible
questions.

## Three replies and a nonuniform reference

This test was specified before the five enumerations of pole triples. Use the
[recoverable comparison signs](DIRECT.md) and the count

$$
 c=(w_A,w_B,w_Bw_C),\qquad k=\#\{j:c_j=-1\}.
$$

At opening 00 all three successive direction products are $1/\sqrt5$.
The independent signs $c_j$ have probabilities
$a=(1+1/\sqrt5)/2$ and $b=1-a$ for plus and minus. Conditional on these
signs the three $y$ signs are independent and fair. Together they
determine the entire triple $j$. Consequently

$$
 U_j=\tfrac18 a^{3-k}b^k,\qquad
 -\ln U_j=\ln(8/a^3)+\beta k,\qquad
 \beta=\ln(a/b)=2\ln\!\left(\frac{1+\sqrt5}{2}\right).
$$

This is a finite reference on 64 positive-probability words. The four
counts at $k=0,1,2,3$ are **8, 24, 24, 8**. The golden ratio in the
log odds comes from the installed angle and pole weights. Equal weight
per pole gives $a=2/3$ and $\beta=\ln 2$. Neither the hierarchy's 137
nor a detuning or electric coupling has been inferred.

Retain $i=(A,k)$ with both signs of A. This is a projection of the
three-page record, since computing $k$ needs B and C as well. Each label
admits

$$
 d_i=4\binom{2}{k-\mathbf1_{\{w_A=-1\}}}
$$

different B,C completions. The factor four counts their orientations.
Eight labels admit four completions and four labels admit eight.
Eight completions occur exactly when the last two $c$ signs differ,
which is **the measured verdict $w_C=-1$**. Thus a second reader can
evaluate $\Omega_A=\ln4+\ln2\,\Pr(w_C=-1)$ using only one verdict.
This is an independent way to compute the count from the same data.
It supplies no independent area instrument.

### The exact first law

The summary reference is $\tau_i=d_i U_j$ for any completion $j$ of
$i$. It is faithful. For any normalized summary distribution $p$ on
these labels, the [cap first law](../../../Lean/Thermodynamics/CapFirstLaw.lean#L56)
gives $\Delta H=\Delta\langle-\ln\tau\rangle-D_{\rm KL}(p\Vert\tau)$.
In particular at the reference, for every normalized tangent,

$$
 \delta H=\sum_i\delta p_i(-\ln\tau_i),\qquad
 \Delta(H+\Omega)=\beta\Delta\langle k\rangle-D_{\rm KL}(p\Vert\tau).
$$

It suffices to fix the **mean** of $k$ to obtain a saturated ceiling and
stationarity. This is weaker than fixing its whole distribution. The
ceiling is $\ln(8/a^3)+\beta\langle k\rangle$. Reaching $\ln64$ would require summary weights $d_i/64$. The
actual reference weights per completion differ across groups.

[`completion_balance`, `fixed_mean_ceiling` and `fixed_mean_tangent`](entropy/Balance.lean)
prove these finite implications. [`pair_balance`](entropy/Balance.lean)
handles the uniform case. [Lean output](records/entropy/lean.txt).
The [receipt calculation](entropy/check.py) establishes the hypotheses
on the measured alphabets separately. Neither Lean nor the measurement
identifies $k$ with proper volume.

The same construction locates the first step of
[`FiniteFirstLawPremises`](../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean#L114-L135).
On full words $-\ln U_j=-\ln\tau_i+\ln d_i$. With the reference fixed,
$\delta H_{\rm full}=\delta H_{\rm summary}+\delta\Omega$. The central
function $\ln d_i$ pairs with the tangent to give the differential of
openness. Writing the other term as $2\pi B_i$ by division gives a
formal split. Measuring a boost energy with that normalization is a
separate obligation. Away from the reference $H_{\rm full}$ can be less
than $H_{\rm summary}+\Omega$ by the mean conditional KL divergence to
uniform completions. The counting maximum is a capacity.

### A nonzero exchange

The four openings 11,12,21,22 receive probabilities
$(a^2,ab-t,ab+t,b^2)$ with $|t|<ab=1/5$. This is a second, explicitly
prepared distribution. At zero its three-page marginal equals 00 word
for word. Across this family $c_A,c_B$ exchange mass between $(+,-)$
and $(-,+)$, while $c_C$ stays independent with its original law.
Every $k$ group keeps its probability. Since
$\Pr(w_C=-1)=2ab-(a-b)t=2/5-t/\sqrt5$, the predictions are

| Summary | Entropy slope at zero | Openness slope at zero |
|---|---:|---:|
| A and $k$ | $+\ln2/\sqrt5$ | $-\ln2/\sqrt5$ |
| B and $k$ | $-\ln2/\sqrt5$ | $+\ln2/\sqrt5$ |
| A alone | $2\ln((1+\sqrt5)/2)$ | 0 |

Swapping A and B in the **comparison signs** reverses the first two
responses. For B and $k$, eight completions occur when $c_A\ne c_C$.
For A alone all four labels have 16 completions. Its gap to $\ln64$
at zero is $\ln2-h(a)=0.103633$ nats. The relative entropy term has a
first-order contribution at a reference away from the counting optimum.

The measured coefficients give **0.309984842829 nats** per unit $t$
in the first line. At $t=0.01$ the change in entropy is $+0.00272613$,
openness changes by $-0.00309985$ and the deficit is $0.00037372$.
At $t=0.1$ the deficit is large enough that both changes are negative.
The [results](records/entropy/results.json) include both signs at both
sizes. The first-order cancellation is local. Weighting the same pole
settings uniformly and matching the opening mixture to that control
changes the verdict slope from $-1/\sqrt5$ to $-1/3$. These are
exhaustive probabilities on the specified preparation, with no sampling
uncertainty. The slopes concern a family of preparations, with no claim
that the law conserves $k$ through resets.

## What ordinary books retain

**A boundary comparison.** Fix the contact order and read just the two
signs of each page, with the [ordinary ideal inputs](SPEC.md#preparation).
The signs are [independent uniform pairs](hierarchy/README.md) conditional
on the earlier sign history. Each distinct page then carries two bits.
The subset comparison matrix and the inclusive past matrix are both
invertible on their respective encodings. From the full next array on
a known past one can recover each earlier type indicator, including
the zero case by absence. Iterating adds no joint entropy. The rank 127
counts distinguishable questions. A new delivery can add information
when the receiver lacked part of that past.

Partition the authors of v4 seals into two sets. If $L$ distinct reply
slots occur in both collections, the mutual information of the sign
records is $2L$ bits, by independence of the remaining slots. For each
author only its longest prefix delivered across the cut counts. Each
crossing contact contributes two distinct directed slots and at most
six slots through the two prefixes, so $2E\le L\le6E$ for $E$ contacts.
[Five archived books](records/books.json) give the following check on
the occurrence sets for each one-home cut against the other homes.
The bits follow from the preparation theorem. The five books alone
cannot estimate the probabilities.

| Homes | Seeds | Homes with 8, 9, 10 shared slots respectively |
|---|---|---|
| 20 | 321, 881 | 4, 12, 4 |
| 80 | 321, 881, 20261224 | 20, 40, 20 |

At seed 321 on 20 homes, homes 0 and 1 both have three contacts yet
share respectively 20 and 16 bits with the other seals. Counting edges
alone fails even for this measure. Mutual information counts overlap,
while openness counts possible completions of a specified summary.

**Keep the requests.** In the ordinary ensemble with the opening hidden,
the first full page is uniform on 48 choices. Conditional on the last
page, two aligned or opposite requests have two possible orientations
each and ten oblique requests have four possible outcomes each. There
are 44 successors. Their conditional entropy is
$\ln24+(5/6)h(a)=3.669315902$ nats. Thus a complete three-page author
record has $48\cdot44^2$ possible words but falls **0.229747464 nats**
below the uniform ceiling. The lack of uniformity that carries the
[angular prediction](hierarchy/ANGLES.md) matters here. A3 relative to
a supplied projection and a uniform counting optimum are distinct tests.

**Follow-up on ordinary records.** The [turn calculation](MODULAR.md)
keeps every delivered page. It supplies the full finite first-law
split for specified sectors, checks one alternative decomposition and
predicts the entropy derivative on a separate set of questions.

## What the gravity proof still needs

1. **Which record belongs to the ball?** Establish the accessible algebra,
   reference and boundary by independent clocks, calibrated ranges and
   shared events. Home 1's earlier B is a direct test of the proposed
   restriction. A valid regional prescription must explain why it
   retains or excludes B. The [causal realization](CAUSAL.md) permits
   multiple metrics. The supplied hand advances with the journal and the
   commuting journal has trivial modular flow.
2. **Which change holds proper volume fixed?** Measure volume and a
   transverse area on those regions. The [paper's stationarity
   theorem](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2387-L2409)
   and [Lean implication](../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L40-L52)
   require the physical ceiling on both sides. For the three-page path,
   if volume is fixed and openness is calibrated to area with one
   positive gain $\eta$, the A projection predicts
   $\eta\dot{\mathcal A}=-\ln2/\sqrt5$. The B projection predicts the
   opposite for its corresponding region. First fix the region map and
   gain on independent data. Reserve a transfer and the second reader
   for a test. A ruler using only the unchanged contacts and version
   counts gives zero, leaving the [whole residual](../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L102-L109).
   The verdict used to count completions cannot double as that ruler.
3. **How precise must the survey be?** For each $k$ the reference
   conditional weights are $d_i/Z_k$ with $Z_k=8\binom3k$. If each
   sector holds mean surveyed volume fixed and
   $|\ln d_i-\eta\mathcal A_i-c_k-\lambda_k V_i|\le\epsilon$, the
   [capacity bound](../../../Lean/ObserverPatchHolography/EinsteinBranch/TileCapacity.lean#L95-L115)
   gives $|\dot H+\eta\dot{\langle\mathcal A\rangle}|\le
   \epsilon\sum_i|\dot p_i|$ after weighting the sectors by their
   fixed masses. For the A path $\sum_i|\dot p_i|=2$. A zero response
   would contradict this calibration for $\epsilon<\ln2/(2\sqrt5)$
   in the absence of other errors. No surveyed $V_i,\mathcal A_i$ have
   yet been identified. The mean constraint on $k$ alone carries no
   volume units.
4. **Which stress?** Independently measure energy, work, momentum and
   conservation on the same histories. The [traceless small-ball
   lemma](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2596-L2629)
   uses $2\pi\int(\ell^2-r^2)/(2\ell)\,\delta T_{uu}\,d^3x$.
   Compare equal sources at the centre and halfway to the rim. In
   this flat ball limit their weights must be in the ratio $1:3/4$.
   Account for trace and edge terms where required. A global count of
   minus signs alone supplies no radial weight, energy scale or current.
   [Ten matched frames](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2645-L2670),
   the signed area to curvature relation, errors and a common coupling
   remain open before a prediction for another observer's light return.

## What bit-string physics contributes

* Noyes's [1991 black-hole comment, p. 2](https://www.slac.stanford.edu/pubs/slacpubs/5500/slac-pub-5693.pdf#page=2)
  uses an information-loss interpretation of horizon area and proposes a
  speculative proton analogy. [Discrete Gravity](https://www.slac.stanford.edu/pubs/slacpubs/5000/slac-pub-5218.pdf#page=2)
  also takes the black-hole entropy relation as input. For Janus the
  useful question is which distinct histories still look identical to
  the observer. Their weighted conditional entropy and the logarithm
  of their count agree only with uniform conditional weights.
* Manthey and Matzke's [Information, Entropy, and the Combinatorial
  Hierarchy](https://doi.org/10.1142/9789814579377_0015)
  ([abstract](https://www.researchgate.net/publication/300432085_Information_Entropy_and_the_Combinatorial_Hierarchy))
  describes an entropy proposal involving conversion to Shannon
  information in a geometric algebra over $\mathbb Z_3$. Only the
  abstract was verified. The binary comparison above is a distinct
  calculation. The full hierarchy array is reversible on its known
  domain. New information for a receiver must be evaluated relative to
  what it already knows.
* An adjacent idea is [Croll's BiEntropy, pp. 3–4](https://arxiv.org/pdf/1305.0954#page=3).
  Here $w_Bw_C$ implements one adjacent XOR in sign notation.
  BiEntropy measures within-string order using empirical bit frequencies
  across derivatives. The ensemble entropy in this experiment weights
  each possible delivered record by the law.
* [Jacobson's entanglement equilibrium argument](https://arxiv.org/abs/1505.04753)
  concerns local vacuum entanglement at fixed proper volume, with
  additional assumptions for nonconformal matter. His [earlier horizon
  argument](https://arxiv.org/abs/gr-qc/9504004) uses heat, temperature
  and horizon entropy. The record calculation above does not establish
  either physical identification.

## Replay

Run from the repository root with the [model environment](../../README.md).
The first two commands inspect the receipts and replay selected inputs
in two other schedules. The loop reruns all 8,640 spheres and compares
every recorded triple. It never overwrites the receipts.

```sh
python -m model.candidate_laws.janus.entropy.check
python -m pytest -q model/candidate_laws/janus/test_entropy.py
for arm in 00 11 12 21 22
do
  python -m model.candidate_laws.janus.entropy.run_stock "$arm"
done
(cd Lean && lake env lean ../model/candidate_laws/janus/entropy/Balance.lean)
```
