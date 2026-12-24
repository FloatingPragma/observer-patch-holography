# Janus · Can later replies measure the required area?

**A local ceiling exists for one restricted reading of the records.**
For a range of fixed gains the predicted agreement probability lies between
**99.925% and 99.99%**. A change of either sign in any of the three
preparation coordinates lowers the combined score near its maximum.
This is a theorem about a statistical geometry. The preparation, the
restriction to later replies and a physical area calibration remain open.
The complete books give a useful counterexample to the geometric reading.

[Observer test](GRAVITY.md) · [Entropy comparisons](ENTROPY.md) · [Receipts and results](records/survey/results.json) · [Scorecard](SCORECARD.md)

**Follow-up.** [Two returns](MODULAR.md) test the entropy derivative
while keeping the complete record. The middle request distribution
varies. The first opening stays fixed within each menu. This gives a
new input to the finite first law, leaving the area calibration open.

## What the observers receive

**2a · Preparation.** Compare home 4 and home 12 on 20 homes, seed 321,
mixed order 2. Authors 0 and 1 answer request 1 with pages A and B.
The four opening pairs 11, 12, 21, 22 give first verdicts
$(a,b)=(+,+),(+,-),(-,+),(-,-)$ respectively. In each pair give each
author first pole 1 or 2 with equal weights. This enumerates the two
orientations of each first page. The ordinary pole law also makes those
orientations fair by antipodal symmetry. The next input is the signed
request, so the first pole has no further effect given the verdict.

Now vary **both** authors' second poles. The earlier [three-page
experiment](GRAVITY.md#the-comparison) varied just one. Take either
request 0 (oblique) or 1 (aligned) independently for each second page.
For each request pair, the [collector](survey/collect.py) executed
$4\times4\times12^2=2304$ complete [Janus](SPEC.md) settlements.
All **9,216** reached equal complete books. Each receipt retains all
three signs per page in the order A, B, U, V. U and V denote the two
second pages. All other inputs stay fixed.

| Receiver | A, B, U available | Both later replies available |
| --- | --- | --- |
| Home 4 | v5 | v6 |
| Home 12 | v6 | v7 |
| Home 19 | | checked at v9 |

The versions are [local commitments](SPEC.md#observer-versions). Each
later page comes with its author's earlier prefix. We deliberately give
the proposed area reader **only the later request labels and verdicts**,
excluding every copy of A and B. The entropy reader keeps both first
pages. This is an analysis choice. Both authors keep their full memory.

**2b · Exact comparison.** Weight the 144 later pole pairs by the product
of the [Janus pole weights](law.py), keeping the prepared first
orientations fair. The [audit](survey/audit.py) verifies the predicted
mass of every delivered word exactly in $\mathbb Q(\sqrt5)$. The two
later verdicts $u,v$ are conditionally independent given $a,b$ and the
requests, with means $i a,j b$. The reliabilities $i,j$ are 1 for request
1 and $1/\sqrt5$ for request 0. Write $x=E[a],y=E[b],z=E[ab]$. Then

$$
p_{ab}=\frac{1+ax+by+abz}{4},\qquad
P(u,v\mid i,j)=\frac{1+ui x+vj y+uvij z}{4}.
$$

For two oblique requests $E[uv]=z/5$. The difference between matching
and mismatching authors is **2/5**, invisible to either later verdict
alone when $x=y=0$. These are exact expectations under specified weights.
The comparisons below reweight the same four preparations. They do
not report agreement frequencies in an ordinary run.

Use the [full-page identity](MEASUREMENTS.md#the-full-page) to group
all twelve second requests after correcting signs. Two have reliability
1 and ten have $1/\sqrt5$. Thus the uniform request law has aligned
fraction $h=1/6$ on each side. We ran two representatives per author.
The other values of $h$ below change the weights of the same records.

## The smallest calibration test

Can a common gain convert a change in area into the opposite entropy
change on every admitted transfer? OPH's [ordinary_calibration](../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L84-L100)
needs one nonzero area change to fix the gain. A second transfer can
refute it. Use the joint entropy $H(p)=-\sum p_{ab}\ln p_{ab}$ in nats.
The first verdicts identify the opening pair. Given it, the two fair
orientations and all later conditional uncertainties have the same
entropy across pairs, by sign symmetry and the [memory rule](DIRECT.md).
Keeping full pages adds a constant here.

The proposed ruler measures how easily receivers distinguish nearby
opening mixtures using the labelled later replies. Give this family the
Fisher metric $g_{mn}=\sum_o\partial_m P_o\,\partial_n P_o/P_o$,
where $o=(i,j,u,v)$ includes the request probabilities. Those
probabilities are fixed across mixtures. Each setting is invertible
on the three contrasts, so $g$ is positive definite in the interior.
A ball of **fixed statistical volume** $4\pi\ell^3/3$ has boundary

$$
A_\ell=4\pi\ell^2-\frac{2\pi}{15}\ell^4 R+O(\ell^6).
$$

This uses the intrinsic part of [Area at fixed volume](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2562-L2585)
for the smooth metric $g$, with sphere curvature positive. Here $R$
is its scalar curvature. The identification with a physical cut and
$2G_{uu}$ requires additional [small-ball premises](../../../Lean/ObserverPatchHolography/EinsteinBranch/SmallBall.lean#L102-L123).
Dropping the constant and higher powers gives the **leading model**
$F=H-\lambda R$ with $\lambda=2\pi\eta\ell^4/15$ in ruler units.
This area is a nonlinear functional of an ensemble. The earlier
[three comparisons](GRAVITY.md#three-comparisons-for-the-whole-preparation-family)
apply to means of fixed per-trial readings.

**One reference, two transfers.** At the follow-up preparation
$p=(3,1,1,2)/7$ transfer unit probability at infinitesimal rate from
either source to 12. Both paths admit either sign. The
[full tensor calculation](survey/tensor.py) gives

| Transfer | Entropy derivative | Scalar derivative |
| --- | ---: | ---: |
| 11 to 12 | $\ln 3$ | $a_3=1.13212333$ |
| 22 to 12 | $\ln 2$ | $a_2=1.16676798$ |

The [Lean implication](survey/Calibration.lean#L25-L37) already rules
out a common positive gain by ordering alone. A larger entropy increase
requires a larger contraction. Here the larger increase has the smaller
contraction, regardless of units.

The ratio is **0.970307**. The required ratio is **1.584963**.
These logarithms come from probability odds. OPH's [Area counts
information](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2325-L2337)
gets the same ratio from independent patches with two or three
continuations, additive areas and monotonicity under lossless embedding.
The openings supply no such patch identification.

A single [area-blind variation](../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L217-L227)
makes the failure explicit. Take
$v=(-a_2,a_2-a_3,0,a_3)/(a_2+a_3)$. Both $p\pm v/4$ are positive.
The derivative of $R$ along $v$ vanishes exactly. The entropy derivative
is **0.216234 nats** per unit parameter. By the triangle inequality at
least one of the two transfers misses by this much for every gain.
This concerns derivatives, with no assertion of equal areas at the
finite endpoints. At rational mixtures and rational $h$, conjugation
of $\sqrt5$ merely permutes the oblique outcomes. Hence both derivatives
of $R$ are rational. A nonzero rational ratio cannot equal
$\ln 3/\ln 2$ since no positive powers of 2 and 3 coincide.

## A strict local ceiling

On the symmetric line $x=y=0$, reversing both verdicts kills both
transverse derivatives. Interchanging authors diagonalizes the Hessian
in $(x+y)/\sqrt2,(x-y)/\sqrt2,z$. **Only one first derivative remains.**
For $z>0$ the required gain is $\lambda=-\operatorname{atanh}(z)/R_z$.
The [record stationarity theorem](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2387-L2409)
uses a saturated upper bound, so check the second derivatives too.

* At the planned $z=1/2$, decorrelate by $z=1/2-t$. The entropy
  derivative is $\ln(3)/2$ and $dR/dt=0.988291$. Thus the leading
  area contracts by $0.413974\,\ell^4$ per unit $t$. The unique gain
  $0.555814$ makes all first derivatives zero. Yet $F_{zz}=+3.133156$.
  The proposed ceiling fails. This failure holds for $0<z^2\le0.9$.
* **Follow-up theorem.** Fix any $\lambda$ in $[1/3800,1/3500]$. There
  is a unique stationary point on the symmetric line within
  $0.9985\le z\le0.9998$. At that point $F$ has a strict local maximum
  in the **full three-dimensional family**. Consequently the hypotheses
  of [saturated_ceiling_on_fixed_volume_path](../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L40-L52)
  hold locally for the leading statistical model on every two-sided
  differentiable path through that point. The gain interval was found
  in the analysis. Its physical value is unknown.
* At $z=0.999$, the gain is $0.00026572449$ and the three second
  derivatives are $-0.462,-912.405,-261.696$. The predicted probability
  that the authors agree is $0.9995$. Home 4 at v6 and home 12 at v7
  would see a match probability **0.5999** on two oblique replies.
  This prediction is conditional on the preparation. At this gain the
  uniform preparation has a larger score, $1.38590$ versus $0.77456$.
  The ceiling is local. A3 has yet to select the reference.

[Proof, exact interval bounds and the small-gain cutoff](SURVEY_PROOF.md) · [Code](survey/ceiling.py)

## What could distinguish a physical area?

**Control the preparation.** Under the [ordinary preparation](SPEC.md#preparation),
condition on both opening directions lying in {1, 2} and both first
requests being 1. The opening pairs remain independent and uniform.
Then $z=0$, the two authors agree half the time and the two oblique
replies also agree half the time. Both first derivatives in $z$ vanish.
A nonzero equilibrium would need a physical reason for observers to
select a different ensemble. Simply retaining only agreements would
impose the signal.

**Control the reader first.** Given the first verdicts and requests,
the later replies carry no further information about the opening
probabilities. The complete record has probabilities $p_{ab}Q(o\mid a,b)$
on disjoint supports, with $Q$ independent of $p$. Its Fisher metric
therefore equals the metric of $p$ alone. The map $p\mapsto2\sqrt p$
gives a patch of a round three-sphere with constant $R=3/2$.
This holds for **any** fixed reader that retains both first verdicts
and only adds data from a fixed conditional channel. For balls fully
inside the patch, rotations relate their centers and preserve their
volumes and areas. The fixed-volume area response is exactly zero
even beyond leading order.
Any single fixed setting also has four outcomes and an invertible
map, so its curvature is constant too. Forgetting both settings after
orienting the signs just replaces $i,j$ by their means and has the
same problem. Keeping the labels with $h=1/2$ gives $dR/dt=0.429705$
at the planned reference, while $h=1/100$ gives $-0.005423$.
The mask and request frequencies can change even the sign.

**Check the scale.** At fixed $\eta$ and metric units, halving $\ell$
divides the leading area derivative by 16. The entropy of the same
whole book stays unchanged. [Two radii](survey/Calibration.lean#L39-L50)
proves that if the area derivatives have an exact ratio of 16, then
stationarity at the same gain requires the identical factor on the
entropy derivatives. A reused book can pass only at zero slope.
This statement applies exactly to the leading coefficients. Finite
radii require the actual measured ratio or a remainder bound. The [cutoff proof](SURVEY_PROOF.md#why-the-radius-matters)
excludes any nonzero symmetric balance for $\lambda\le 1/4000$ in
this model. The high-agreement solution also lies close to the edge of
the mixture domain. A physical comparison must establish that the
surveyed balls fit, with controlled errors in area and its variations.

**A sufficient next premise.** OPH's [entropy and energy lemma](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2596-L2629)
suggests testing a *regional* entropy change proportional to $\ell^4$.
For example, suppose on a common neighborhood the independently
surveyed area and regional entropy, up to preparation-independent
constants, obey
$A_\ell=-(2\pi/15)\ell^4 R+o(\ell^4)$ and
$S_\ell=c\ell^4 H+o(\ell^4)$, including the first two derivatives,
with independent $c>0$ and $2\pi\eta/(15c)$ in the proved interval.
Then $(S_\ell+\eta A_\ell)/(c\ell^4)$ converges up to constants in
two derivatives to $F$. A small closed neighborhood of the strict
maximum has a negative definite Hessian throughout and a strict
boundary gap. Both persist for sufficiently small balls, giving
a unique nearby interior maximum and exact stationarity there.
This sufficient condition still requires the law to select that
reference. It supplies no measured stress or absolute length unit.

**Smallest comparison.** Use a separately calibrated range or clock
and a transverse survey, keeping the earlier replies available.
Measure whether the two transfers above preserve the same proper
volume. If needed, remove a measured volume direction with
[fixed_volume_iff](../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L55-L65)
and recompute the contrasts. Hold one transfer out and check the
regional entropy and area changes again at half radius. Conditional
memory alone explains the recorded replies so far. Still open are
physical region selection, the local first law, and the [exterior
gravity prediction and strength](GRAVITY.md#two-directions-suffice-in-a-static-round-exterior).

## Reproduce

The [Lean receipt](records/survey/lean.txt) records the four implications
checked using the existing stationarity theorem. The conditional
implications and the [curvature calculation](SURVEY_PROOF.md) have
different scopes.

Run from the repository root with assertions enabled. The audit reads
all four receipts and recomputes the certificates. The loop executes
the law to settlement and compares every receipt without overwriting it.

```sh
(cd Lean && lake env lean ../model/candidate_laws/janus/survey/Calibration.lean)
python -m model.candidate_laws.janus.survey.audit
python -m pytest -q model/candidate_laws/janus/test_survey.py
for setting in 00 01 10 11
do
  python -m model.candidate_laws.janus.survey.collect "$setting"
done
```
