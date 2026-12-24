# Can the observer predict an entropy change from two returns?

**Yes, on a specified family of preparations.** Keep every delivered
page. Two separate experiments that repeat their first question predict
the entropy derivative of a third experiment as the distribution
of the middle question varies about uniform. Only the first and last verdict of
each return enter the prediction. The test on the third experiment
uses its complete record.

[Scorecard](SCORECARD.md) · [First-law hypotheses](../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean#L114-L135) · [Receipts](records/modular/results.json) · [Regional test](#which-record-could-be-a-physical-ball)

## The three finite equalities

**2a · What is being compared?** For each author and each slot read
its signed direction $r=wq$ from [the two reports](MEASUREMENTS.md#the-full-page).
On a delivered collection keep one copy of each addressed page. Every
copy agrees and comes with its earlier prefix. Given the contacts,
the slots and the collection, these distinct prefixes recover the
whole collection. The [delivery rule](SPEC.md#settlement) fixes which
pages arrive independently of their signs. Hold the schedule and the
selection of the collection fixed across variations.

The ordinary reference draws opening directions and requests independently
and uniformly, with the prescribed independent poles. The opening is
hidden from the receiver. The first page is uniform on 48 words. Put
$a=(1+1/\sqrt5)/2$, $b=1-a$, $h=-a\ln a-b\ln b=0.589514486$ nats.
The [angle measurement](hierarchy/ANGLES.md) fixes the cosine in these
probabilities. The [service check](modular/ordinary.py) verifies the
following table for each of the twelve incoming directions.

| Turn of the signed direction | Cosine | Distinct next pages | Probability of each page | Class probability |
|---|---:|---:|---:|---:|
| S, straight | 1 | 4 | $1/24$ | $1/6$ |
| A, acute | $1/\sqrt5$ | 20 | $a/24$ | $5a/6$ |
| B, obtuse | $-1/\sqrt5$ | 20 | $b/24$ | $5b/6$ |

There are two parallel or antiparallel requests. Either gives the
same signed output direction, with two sign orientations. For ten
oblique requests the successive signed directions can have either
angle, again with two orientations. This follows from the full-page
identity and the [one-step update](DIRECT.md). With the settings
included, a complete author can deliver $48\cdot44^2=92,928$ words.

**Minimal premise.** Group words by the sequence of S, A and B for
each author. Call the resulting label $i$. Let $P_i$ be its measured
probability and $d_i$ the number of distinct public words in it.
If there are $J$ nonempty authors and $n_S,n_A,n_B$ turns, then

$$
d_i=48^J 4^{n_S}20^{n_A+n_B},\qquad
P_i=(1/6)^{n_S}(5a/6)^{n_A}(5b/6)^{n_B}.
$$

At each step the same number of distinct extensions and the same
probability per extension apply whatever the previous signed direction.
Induction and independence across authors give **one checkable identity**
for every legal word $w$ in sector $i$,

$$
\tau_w=P_i/d_i>0.
$$

This proof counts public words. Several private pole tapes producing
one word increase its probability but give it no extra multiplicity.
For conditioned menus use the actual counts below. The [ordinary
replays](records/modular/views.json) reproduce five archived books on
20 and 80 homes, seeds 321 and 881 plus 20261224 on 80. The check
covers 3,120 collections from v4 through settlement. There are 194
authors with two oblique turns, with AA, AB, BA, BB counts 106, 35,
43, 10. These five runs test the decoding. The probabilities follow
from the transition law.

## Applying the OPH theorem

Choose the angle label as the central sector, a one-dimensional
internal block for each label and the uniform set of $d_i$ records
as its edge. This is a specified finite decomposition. The
[central-sector convention](../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean#L5-L16)
puts the entropy of the labels in the bulk. In that convention set
$2\pi B(w)=-\ln P_i$ and $Z(w)=\ln d_i$. The three equalities hold
on every zero-mass tangent $v$ of the legal word simplex.

1. The derivative of Shannon entropy is the pairing with $-\ln\tau$.
   The constant $-1$ drops out because $\sum v_w=0$.
2. The measured factorization gives $-\ln\tau_w=2\pi B(w)+Z(w)$.
3. The log multiplicity pairs with the change of sector populations
   to give the edge differential. Explicitly,
   $\sum_w v_w Z(w)=\sum_i(\sum_{w\in i}v_w)\ln d_i$.

[The Lean proof](modular/Turns.lean) supplies the factorization to
[thermoFirstLawData_passes](../../../Lean/Thermodynamics/EinsteinPremiseLink.lean#L96-L116)
and applies [finite_bulk_edge_central_first_law](../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean#L121-L135).
At finite displacement the exact remainder is
$-D_{\rm KL}(p\Vert\tau)$ in the
[entropy difference](../../../Lean/Thermodynamics/EinsteinPremiseLink.lean#L70-L89).
A redistribution within a sector can lower conditional entropy at
second order. The derivative claim needs conditional uniformity
at the reference only.

[Lean output](records/modular/lean.txt) lists only the standard
axioms. The pointwise logarithm identity holds on any set of words.
Finiteness enters at the step that
sums over the word alphabet. The simulation checks supply the
word counts and probabilities separately.

**Scope.** The factor $2\pi$ here is the normalization of a dimensionless
modular score. We have no measurement of a boost generator or of
conserved stress in physical units. The entropy of the full record is
unique given the preparation. The allocation to bulk and edge depends
on the algebra. Keeping all request labels and verdicts as the sector
instead leaves only the independent fair orientations. Their number is
fixed, so the edge derivative is zero. Both decompositions reproduce
the same full readings. A physical reason to select a sector is open.
The commutative journal has trivial modular automorphisms.

## Two returns predict a third experiment

**2a · Protocol.** On 20 homes with seed 321 and mixed schedule 2, fix
author 0's opening, first request and first pole to $e$. The first
verdict is positive. Use requests $(e,q,f)$, with $q$ uniform at the
reference, and vary its twelve probabilities while keeping the pole
law fixed. The [collector](modular/collect.py) runs the actual law to
settlement for all $12^3$ choices of $q$ and the last two poles per
menu. It compares every delivered prefix to the final book. All
other authors' inputs are fixed. Weight the pole pairs by their
specified probabilities. The input enumeration is exhaustive, so there
is no sampling error for these conditional predictions.

| First and last requests | Role | Complete runs |
|---|---|---:|
| 1,1 and 0,0 | Measure reversals for axes 1 and 0 | 3,456 |
| 1,0 | Check the first mixed menu | 1,728 |
| 5,5 | Measure reversals for axis 5 | 1,728 |
| 1,5 | Held-out mixed menu | 1,728 |

These 8,640 settlements have different inputs from the [earlier
8,640 three-page trials](ENTROPY.md). The two-return formula was
developed during the first comparison. The 1,5 experiment was reserved
after that deduction. Home 5 at v4 holds the first two pages and
at v5 all three. Home 19 sees all three at v8 and keeps them at v9.
The clocks are [local journal versions](SPEC.md#observer-versions).

**Predictor.** Let $M_e$ be the probability of opposite first and
last verdicts on $e,q,e$. When $q$ shares the axis of $e$ the signed
direction returns exactly. Otherwise the return reverses when precisely
one of two independent comparisons is obtuse, with probability
$2ab=2/5$. Thus $M_e=(2/5)\Pr(q\text{ oblique to }e)$.
The uniform-pole control on the same issued inputs gives $4/9$ in
place of $2/5$.

Each oblique step adds $h$ nats of conditional entropy beyond the
fair orientation. For any middle distribution $p$, write $U$ for
uniform and $\Delta$ for a change from it. The first page is fixed.
The two later pages reveal $q$. Hence

$$
\Delta H_{e,q,f}=\frac{5h}{2}\,\Delta(M_e+M_f)-D_{\rm KL}(p\Vert U).
$$

Indeed the two orientations contribute a constant $2\ln2$ and the
change of the middle request entropy is $-D_{\rm KL}(p\Vert U)$.
For home 5 at v4 only $M_e$ enters. The return readers need no
access to $q$ in any individual trial. They require the **same**
distribution of $q$ across the experiments.

For a finite change the relative entropy term requires the middle
distribution as well. Transferring probability between antipodal
middle requests keeps both return rates fixed while reducing the
full entropy by exactly that term.

**Edge prediction.** With first page fixed the two-page sectors have
sizes 4, 20 and 20. For $e=f$, the full sector SS has size 8 and
each two-oblique sector has size 40. For $e,f$ on distinct axes
each one-oblique sector has size 8 and each two-oblique sector has
size 32. These counts include the orientations of both later pages.
The edge derivative for the mixed menu is therefore
$(5\ln4/2)\,\delta(M_e+M_f)$, and for a repeat it is
$(5\ln5/2)\,\delta M_e$. Subtraction gives the angular bulk response.
The [audit](modular/reader.py) checks the three scores separately
against eleven independent request transfers per menu.

For example, move unit probability at infinitesimal rate from the two
ports aligned with $e$ to the ten others, uniformly within each class.
The [measured derivatives](records/modular/results.json) are in nats
per unit probability moved.

| View | Full entropy | Angular bulk | Edge |
| --- | ---: | ---: | ---: |
| Two pages at 5:v4 | +0.589514 | −1.019923 | +1.609438 |
| Three, repeat at 5:v5 | +1.179029 | −0.430409 | +1.609438 |
| Three, mixed at 5:v5 | +0.471612 | −0.637424 | +1.109035 |

For a repeat the two turns change together. For a distinct final
axis, moving off the first axis makes the last turn straight one
fifth of the time, so the net increment is $4/5$ of a turn.

For comparison, if the last question is independent and uniform,
the chance it is oblique to any middle question is always $5/6$.
Then the full slope stays at $h$ for the same intervention, even
after the last page arrives. The differing outcomes depend on which
question the observer asks.

**Can a single final verdict do it?** For $(e,f)=(1,0)$ transfer
probability at rates $-1,(1+\sqrt5)/2,(1-\sqrt5)/2$ on middle
ports $1,4,8$ respectively. All probabilities remain positive for
either sign of the parameter up to $1/24$. The conditional mismatch
probabilities for these ports are $b,2/5,3/5$. Their change cancels
exactly. The final orientation is fair, so the complete final page
has unchanged distribution. Yet the full entropy derivative is $h$.
Two returns resolve this difference. Repeating the test on the
reserved menu uses the [recorded port choices](records/modular/results.json).

**Ordinary control.** On the [five ordinary books](records/modular/views.json),
include an antipodal final request by reversing its verdict. All 15
aligned returns match. There are 22 reversals in 43 oblique returns.
That sample cannot distinguish $2/5$ from $4/9$ reliably. The exact
probabilities above come from the prepared exhaustive measurements.

## Which record could be a physical ball?

**2b · A transfer that conserves the number of oblique turns.** In
a mixed menu transfer mass from $q=e$ to $q=f$. Both alternatives
have precisely one oblique comparison. It moves from slot 3 to slot 2.
The final page has exactly the same distribution in both cases.
At 5:v4 the full entropy derivative is $h$. At 5:v5 and every later
version it is zero. The angular bulk has derivatives $h-\ln5$ and
zero, while the edge has $\ln5$ and zero. A preparation can move a
recorded turn between slots. No dynamics of a freely moving particle
has been inferred.

**A test requiring no absolute energy unit.** Suppose these are
concentric balls of radii $r<R$ on one physical slice, and the chosen
entropy derivative $s$ measures a positive amount of stress moved inward
with no other terms. From the [flat diamond first law](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2596-L2638)
one amount $m$ moved from distance $d_o$ to $d_i\le d_o$ gives

$$
R s_R=\pi m\left[(R^2-d_i^2)_+-(R^2-d_o^2)_+\right].
$$

This is nondecreasing with $R$, including when either location crosses
the boundary. Sum over any number of such moves. Thus $R s_R\ge r s_r$.
A positive inner change followed by zero fails for **every** finite
ratio. At $R=2r$ the common absolute error must be at least $h/3$,
or **0.196505 nats** per unit transfer. For the angular bulk alone
the opposite transfer gives a lower bound $(\ln5-h)/3=0.339974$ if
that direction is proposed as inward. [Lean implication](modular/Radial.lean)
and [check](records/modular/radial.txt). A positive added source has
the stronger [doubling constraint](../../../Lean/ObserverPatchHolography/EinsteinBranch/SourceApertures.lean#L40-L73).
Versions provide neither a common stress slice nor radii. This test
excludes the stated reading under those hypotheses only. Other signed
sources, additional boundary or trace terms and other regional
assignments remain possible.

**What would discharge the physical premise?** The measured finite
identity makes the required next comparison explicit. For instance,
if the full mixed record is independently identified with the relevant
entropy of a ball, the two returns must give

$$
\frac{5h}{2}\,\delta(M_e+M_f)
=2\pi\sum_j \frac{(\ell^2-d_j^2)_+}{2\ell}\,\delta E_j
$$

up to measured errors, with $\delta E_j$ independently weighed on
that same cut. If only the angular bulk is appropriate, replace $h$
by $h-\ln4$ for this mixed menu and account separately for the edge.
Choosing a decomposition to enforce the equality would lose the test.
The two returns predict the **left side**. They are generated by the
same request statistics and supply no independent stress measurement.

For a smooth central density the right side has leading coefficient
$8\pi^2\ell^4/15$ times the density change. A localized pulse need
not obey this fourth-power scaling. At fixed radius compare a pulse
at the centre with an independently matched one at half radius.
The predictions are in ratio $1:3/4$. For a smooth profile instead
compare two radii and measure the separate source moments.
[RegionalMoments.bulk_error](../../../Lean/ObserverPatchHolography/EinsteinBranch/RegionalMoments.lean#L8-L33)
bounds the bulk error from a measured representation error, total
weight, absolute weight and stress oscillation. It feeds the
[ten-frame bound](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2645-L2667)
once stationarity and the area survey hold on the same balls. The
proper ranges, common stress calibration, conservation and control
of the small-radius errors remain open. OW-26 still needs the
[exterior response and absolute strength](GRAVITY.md).

## Reproduce

From the repository root, with assertions enabled. The ordinary check
runs the local service and all five archived settlements. The reader
checks the stored deliveries and the predicted derivatives. The loop
runs all five experimental menus to settlement again.

```sh
python -m model.candidate_laws.janus.modular.ordinary
python -m model.candidate_laws.janus.modular.reader
python -m pytest -q model/candidate_laws/janus/test_modular.py
for menu in 00 11 55 10 15
do
  python -m model.candidate_laws.janus.modular.collect "$menu"
done
(cd Lean && lake env lean ../model/candidate_laws/janus/modular/Turns.lean)
(cd Lean && lake env lean ../model/candidate_laws/janus/modular/Radial.lean)
```
