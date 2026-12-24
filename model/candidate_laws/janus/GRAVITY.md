# OW-26 · Can a shared reading predict the fall of a released probe?

**A signal survives in the complete records.** Screen home 4 at v5 and
home 12 at v6 can measure the same change in correlations. Every author
considered separately has unchanged reply probabilities. The joint
entropy changes by **0.549306 nats per unit transfer** at the selected
preparation. The number of completions stays constant for every actual
journal version in this experiment. A boundary inferred just by counting
those completions would miss the entire signal.

[Scorecard](SCORECARD.md) · [Entropy proof and preparations](ENTROPY.md) · [Measured comparison and external calculation](records/entropy/gravity.json) · [Code](entropy/gravity.py)

**Independent calibration attempt.** A [second experiment](SURVEY.md)
varied both authors' later replies and masked the earlier pages for the
survey. At the reference below it gets the contraction sign and fails
the ceiling. A [strict local maximum](SURVEY.md#a-strict-local-ceiling)
exists for some strongly correlated mixtures in the leading statistical
geometry. The complete transcript and the restricted survey give
different answers. Physical calibration remains open.

**Regional source test.** [Two return experiments](MODULAR.md)
predict a full-record entropy derivative from endpoint measurements.
The [inward transfer test](MODULAR.md#which-record-could-be-a-physical-ball)
shows why identifying successive versions with larger physical balls
would require an independent check.

## The comparison

**2a and 2b.** Replay all [8,640 complete Janus trials](ENTROPY.md#what-arrived)
on 20 homes, seed 321 and mixed order 2. Compare every public collection.
The repair and memory rules are unchanged.
A is 0's first reply. B and C are 1's first two. Every other input is
held fixed. Once these replies are known, each author's next input is
the previous signed request. Thus the three replies determine every
other page and delivery in this preparation. This follows from the
[update and seal rule](network.py#L121-L149) and was checked in the replay.
The reading is a probability distribution across runs. Every version
in a run is on the named observer's [own hand](SPEC.md#observer-versions).

The [view comparison](entropy/views.py) groups triples by equality of
complete local records at each of the **180** home and version choices.
It compares the actual records before computing digests. Earlier replies
are prefixes of the sealed replies. Earlier collections follow by taking
the smaller radius on this fixed network. The six labels below describe
which of the three varying pages distinguish exactly the same trials as
the whole local record. Other pages are still present. Each group has
$d$ possible joint records on the preparation support.

| Distinguished pages | Home and version choices | $d$ | First entropy change per unit transfer |
|---|---:|---:|---:|
| none | 78 | 64 | 0 |
| A | 10 | 16 | 0 |
| B | 4 | 16 | 0 |
| B,C | 6 | 4 | 0 |
| A,B | 2 | 4 | $+\ln3/2$ |
| A,B,C | 80 | 1 | $+\ln3/2$ |

Only home 4 at v5 and home 12 at v6 see precisely A,B. Each sees
neither at its preceding version and all three at the next. Home 1 at v4 and
home 19 at v9 both see the last line. [Version table and public
digests](records/entropy/views00.json) · [11](records/entropy/views11.json)
· [12](records/entropy/views12.json) · [21](records/entropy/views21.json)
· [22](records/entropy/views22.json). The latter four receipts partition
the 64 public possibilities and agree on their digests with the first.
The two receivers and this contrast were identified in follow-up analysis.

## Change only the agreement rate

Use the [four signed openings](ENTROPY.md#two-replies-and-the-combinatorial-hierarchy)
with correlation $r=1/2-t$ near $t=0$. The preparation at zero puts
probabilities $(3,1,1,3)/8$ on openings 11,12,21,22. The experimenter
selects this distribution. Neither the value $1/2$ nor the quiet
reference is forced by A3.

For the two verdicts $w_A,w_B$ the probability of a match is $(1+r)/2$.
Each verdict is fair. Each orientation is independently fair. Thus

$$
 P(A,B)=\frac{1+r w_Aw_B}{16},\qquad
 H(A,B)=3\ln2+h((1+r)/2).
$$

The next page depends only on B and its fresh pole. Neither the
distribution of A nor that of B,C changes. The verifier checks the
zero derivatives of their individual probabilities exactly. For a
receiver with both A and B, the entropy slope is
$\frac12\ln((1+r)/(1-r))=\ln(3)/2$ at the reference. The same change
appears in the entropy of A conditional on B. A reader can infer it
from verdict matches alone. Decorrelation all the way to $r=0$ gives
$3\ln(3)/4-\ln2=0.130812$ nats. Mutual information drops by the same
amount. Changing $r$ to $-r$ reverses the excess of matches but leaves
entropy unchanged. At the uncorrelated reference the first derivative
is zero. These controls distinguish entropy from a linear vote count.

**What fails?** Each native view in the table has a constant number of
completions per label. The two shared readings have a nonzero entropy
slope and zero openness slope. They do not achieve the counting optimum
at this correlated reference. If a proposed area depends only on those
counts or on the unchanged contact graph, the absolute
[stationarity residual](../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L102-L109)
is $\ln(3)/2$ for every gain. The [saturated summary tests](ENTROPY.md)
answer a different question. No conclusion about a separately measured
transverse area follows from this exclusion.

The OPH [overlap theorem and omitted-entropy corollary](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L3360-L3385)
explain why the joint measurement is interesting. They require the same
physical balls, a stress comparison, the whole boundary and a common
coupling. [`overlap_response_difference_bound`](../../../Lean/ObserverPatchHolography/EinsteinBranch/DarkSector.lean#L146-L163)
subtracts two already calibrated equations. Unchanged individual reply
distributions do not yet establish equal ordinary stresses. The source
might be entirely a correlation introduced by the preparation. Require
an independent energy or motion response and a transport test before
attributing stress to it.

## A survey target with no gravitational input

The match test gives a quantitative prediction before measuring any
acceleration. Fix the region and its survey procedure independently.
Suppose the above transfer passes through a quiet reference at $r=1/2$,
preserves proper volume and measures the regional entropy in the OPH
balance. Suppose also the mean surveyed area is an expectation of a
fixed per-trial reading. Let $\mathcal A_+$ and $\mathcal A_-$ be its
conditional means on matching and mismatching verdicts. Within either
class the relative weights of all records are unchanged by the transfer.
Only their total probabilities change, at rates $-1/2$ and $+1/2$.
Hence $\dot{\mathcal A}=(\mathcal A_- - \mathcal A_+)/2$.

The [fixed-volume stationarity implication](../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L40-L52)
now gives a target for an independent measurement, using an area per
bit $A_{\rm bit}=\ln(2)/\eta$ calibrated on a separate one-bit transfer.

$$
 \eta(\mathcal A_+-\mathcal A_-)=\ln 3,\qquad
 \frac{\mathcal A_+-\mathcal A_-}{A_{\rm bit}}=\log_2 3=1.5849625\ldots
$$

If the stationarity residual has absolute value at most $\epsilon$ nats
per unit transfer, the ratio can miss by at most $2\epsilon/\ln2$,
before survey and calibration uncertainties. For counts that are uniform
within each class and calibrated to area with the same offset, this
would require **three completions for every one**. The actual AB views
give four and four. The ABC views give one and one.

**A stronger exclusion.** Any fixed per-trial area estimate additive in
the two authors' separate records has zero contrast. Conditional on
either match class, the A and B,C marginals separately have the same
distribution. Even a nonlinear function of their separate ensemble
distributions cannot vary under this transfer. A successful independent
ruler must be sensitive to joint information. A rule assigning area
directly by the match bit would encode the desired response. Reserve
the bit for sorting an independent survey after measurement.

The conditional ratio is a prediction for this preparation. At $r=0$
in the **same four-opening family**, stationarity would require a zero
contrast if that were the quiet reference. With the same conditional
records and ruler the two predictions are incompatible. The ordinary
ensemble shares the zero-correlation pair marginal but can differ in
the other survey inputs. The selection of a reference is essential. A varying
cut or a nonlinear area reconstruction must account for its own
derivative before using this test.

### Three comparisons for the whole preparation family

One can check the full entropy ceiling on this family with three area
comparisons. Suppose the same region and fixed proper volume can be
maintained while varying **all four** preparation probabilities $p_j$
for $j=11,12,21,22$, with independent pole draws unchanged. This is
stronger than admitting the single transfer above. Let $A_j$ be the
mean surveyed area conditional on the two verdicts that identify $j$.

At home 4 v5 or 12 v6, the joint entropy is $H(p)+\ln4$ because each
opening has four equiprobable records and the supports are disjoint.
At home 1 v4 or 19 v9 it is $H(p)+3\ln2+h(a)$ with the same
[a as in the three-reply test](ENTROPY.md#three-replies-and-a-nonuniform-reference).
The additional conditional entropy is independent of $p$. Let
$p_*=(3,1,1,3)/8$. For either view, the [cap identity](../../../Lean/Thermodynamics/CapFirstLaw.lean#L56)
gives the finite difference from this reference

$$
 \Delta(H+\eta\langle A\rangle)=
 \sum_j(p_j-p_{*j})(\eta A_j-\ln p_{*j})-D_{\rm KL}(p\Vert p_*).
$$

Thus a ceiling attained there is **equivalent on this family** to

$$
 A_{11}=A_{22},\qquad A_{12}=A_{21},\qquad
 \eta(A_{11}-A_{12})=\ln3 .
$$

Necessity follows by transferring mass in both directions between
any two labels. The KL derivative vanishes and a nonconstant coefficient
would increase the sum in one direction. Conversely the three tests
make the coefficient constant, leaving exactly the negative KL term
for every mixture. If the four coefficients have spread at most
$\delta$, the error in this last identity is at most
$\delta\sum_j|p_j-p_{*j}|/2$ by subtracting their midpoint.
If only a fixed-mean-volume subspace is accessible, one must allow
an additional coefficient proportional to surveyed volume, as in
[`fixed_volume_iff`](../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L55-L68).

This reduces a family of potential area tests to two nulls and one
contrast. The contrast would give
$G_{\rm SI}=c^3(A_{11}-A_{12})/(4\hbar\ln3)$ **if** the common
physical gain and absolute length calibration have been established.
It is a conditional estimator. Fitting an area scale to the desired
force or selecting the reference to reproduce that gain would be
circular. Reserve the two equalities and a second preparation as
checks. No area measurements were supplied to the calculation.

## Two directions suffice in a static round exterior

The [paper's theorem `thm:two-exterior-balances`](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L3300-L3330)
gives a shorter target than a complete reconstruction of the Einstein
tensor. Its hypotheses include a regular centre, increasing surveyed
area radius $R$, static spherical geometry
$ds^2=-w\,dt^2+dR^2/f+R^2d\Omega^2$, $f,w>0$, zero cosmological term
and a connected stress-free exterior. Establish the entropy, source and
area balance in the rest direction throughout, plus one nonzero radial
boost at **each exterior place**. Two isolated samples do not suffice.
The two Janus receivers above have no assigned boosts.

In units $c=\hbar=1$ let $M=\int4\pi R^2\rho\,dR$ for the entire source,
$G=1/(4\eta)$ and $\mu=GM$. Observers track the area radius of a
released probe against the probe's proper time $\tau$. At release
from rest they infer $g=-d^2R/d\tau^2=\mu/R^2$. A freely falling
accelerometer on the probe itself reads zero. Static balance alone also permits
constant $w$ with the same spatial metric and zero pull. This is the
control the moving comparison must reject. The [Lean shell theorem](../../../Lean/Geometry/InverseSquareShellLaw.lean#L120-L142)
separately proves the exponent given a radial flux normalization on its
specified carrier. It does not supply the physical normalization.
[`inward_acceleration_of_extra_mass`](../../../Lean/ObserverPatchHolography/EinsteinBranch/DarkSector.lean#L164-L175)
already assumes the inverse-square equations.

**A bound for the held-out reading.** In the same static metric, put
$X=[R(1-f)]'$, $P=f-1+Rfw'/w$ and $E=X-8\pi G R^2\rho$.
Let $u=\sinh^2 s>0$ for the radial rapidity and
$Q=(1+u)X+uP$ outside. These are radius-squared contractions. If
$|E(x)|\le e(x)$ throughout the interior and exterior under test and
$|Q(R)|\le q(R)$ outside, then

$$
 \left|R^2g(R)-GM\right|
 \le \tfrac12\int_0^R e(x)\,dx+
 \frac{R}{2u}\big[q(R)+(1+u)e(R)\big].
$$

Indeed $R(1-f)=2GM+\int_0^R E\,dx$ outside by regularity.
The release equation gives $2R^2g=R(1-f)+RP$. Substitute
$P=(Q-(1+u)E)/u$ and take absolute values. Compare $R$ and $2R$
with the same enclosed source. Subtracting before bounding cancels
the entire interior integral up to $R$. Exact balance predicts one
quarter the acceleration at twice the radius. A null and a changed
source distinguish this from zero or an arbitrary normalization. Carry
uncertainties in mass, clocks, radius and the common gain as well.
This extension is a paper calculation. No Janus force data enter it.

## What bit-string physics predicts for the strength

Noyes associated a terminal hierarchy count with the inverse dimensionless
proton coupling in [Discrete Gravity, pp. 7–8](https://www.slac.stanford.edu/pubs/slacpubs/5000/slac-pub-5218.pdf#page=8).
His [later comparison table](https://www.slac.stanford.edu/pubs/slacpubs/8750/slac-pub-8779.pdf#page=7)
gives the specific correction

$$
 N_G=\frac{\hbar c}{Gm_p^2}
 \stackrel{?}{=}(2^{127}+136)\left(1-\frac{1}{3\cdot7\cdot10}\right).
$$

**External numerical check.** Using [NIST CODATA 2022](https://physics.nist.gov/cuu/Constants/Table/allascii.txt)
for $m_p,h,c$ gives $G=6.641893\times10^{-11}$ without the correction
and $6.673672\times10^{-11}$ with it, in SI units. The measured
$6.67430(15)\times10^{-11}$ is used only for comparison. The corrected
value is **94.1 ppm low**, about 4.19 quoted standard uncertainties,
including the much smaller propagated proton mass uncertainty by linear
addition. This tests the stated formula as exact. It is no statistical
test of all bit-string models. The benchmark value
$\log_2 N_G=126.992978$ concerns a dimensionless ratio. Interpreting that
logarithm as 127 independent random bits needs its own proof.

An [80-home preparation at seed 321 in descending order](records/hierarchy/pasts.json) gives
home 8 rank 127 and home 79 rank 124 at their v15 readings. Replacing
the exponent by each observer's local rank would make their inferred
couplings differ by a factor very nearly eight. That excludes this
particular universal calibration. Using an abstract common cardinal
would still need a derivation of its relation to a measured mass,
action unit and area. No Janus repair selects the correction in this test.

**A useful translation.** Let $\bar\lambda_p=\hbar/(m_pc)$ be the
reduced proton Compton length and measure entropy in nats.
[OPH's area gain](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2692-L2706)
in SI units is $\eta=c^3/(4\hbar G)$. Hence

$$
 N_G=4\eta\bar\lambda_p^2,\qquad
 \frac{A_{\rm bit}}{\bar\lambda_p^2}=\frac{4\ln2}{N_G}.
$$

This is the comparison to derive from Janus without measuring gravity.
Identify a rest mass and action scale independently. Survey area and
volume, with a transverse ruler, on the same regions as the source.
Reserve the above decorrelation transfer. If it is a physical
fixed-volume transfer, stationarity requires
$\dot{\mathcal A}/\bar\lambda_p^2=-2\ln3/N_G$.
The historical formula would predict $-1.29759\times10^{-38}$ per unit
transfer. A dimensionless ratio still needs a Janus proton identification
to use that number. An exact finite chain can establish the reading below
instrument resolution. Importing the historical number as the gain
would leave OW-26's strength supplied.

## Replay

From the repository root, the loop re-executes the full five preparations
and compares each receipt, with no writes to the archive. The final command
reads the receipts, computes the entropy contrasts, then evaluates the
external comparison separately.

```sh
for arm in 00 11 12 21 22
do
  python -m model.candidate_laws.janus.entropy.views "$arm" | diff - "model/candidate_laws/janus/records/entropy/views$arm.json"
done
python -m model.candidate_laws.janus.entropy.gravity
```
