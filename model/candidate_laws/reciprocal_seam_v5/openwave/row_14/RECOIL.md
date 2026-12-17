# Does the split profile give a positive recoil price?

**OW-14 · 2a.** Start with the [flat split preparation](UNIFORM.md).
Its neutral centre reads positive and its rim negative. Give opposite
phase impulses on fresh copies. **Every nonconstant phase pattern on
the 252 charge layouts lowers the mean delayed sweep price** on both
N and P. This includes every nonconstant radial phase gradient on the
World records. A single unread charge bit gives a direct test.

[Calculation](recoil.py) · [Receipt](recoil.json) · [Checks](test_recoil.py)

## One question at the centre

Use the [registered ten homes](../baryons/GUIDE.md) of job
20261216-v5-r13952-02, shot zero. The receipt repeats the manifest
digest and homes. These are follow-ups on archival contacts. The nine
active homes start in a uniform lottery of charge layouts with two
alternating colour triples on positive ranks 123 and 456. Park a 4
on N and a 5 on P at seat 9. Retain the zero exterior, cumulative
fields in thirds and [release](../../SPEC.md#release-and-detection)
without the shortcut or face turns. The preparation and isolation
are supplied. Count local waits as the homes repeat (6,2), (7,1,5),
(4,0), (3) by left seat.

1. Wait a sum of twelve independent uniform draws on 0 through
   262143, in complete sweeps. At that boundary have **1557804352**
   at seat 4 copy one binary answer or do nothing. Supply a record
   preserving coherence within each answer and continue, keeping
   both outcomes. A destructive terminal measurement cannot do this.
2. Append an independent second delay with the same law. Any fixed
   additional whole sweeps on either side are allowed. Compare
   the centre charge and the sum at **1557806147** and **1557806850**
   using terminal sharp reports on fresh copies.
3. Read the [sweep price](../baryons/SPLIT_COST.md) just before each
   of the next four layers on separately stopped copies. Add the nine
   squared electric cuts divided by 108 at each stop including the
   parked cut, plus π/2 per odd answer on each active dressed exchange.
   Supply the odd analyser. The electric term alone uses sharp reports.
   The unit is radians per sweep.

The table gives copy minus no copy before the finite error allowance.

| Centre question | N price | P price | N centre charge | N rim charge |
|---|---:|---:|---:|---:|
| 4? | −.07841 | −.11987 | −.00118 | +.00402 |
| 5? | −.13184 | −.06581 | −.00208 | +.00683 |
| Positive? | −.17246 | −.15310 | −.00270 | +.00893 |

For the positive bit the electric part alone drops by .02865 N and
.03886 P. N still shows a positive centre and negative rim. Starting
the same layouts with equal coherent amplitudes gives **rises** of
.19619 N and .19273 P in the total. Randomizing the triples over all
ten partitions gives exactly zero change because the input is then
proportional to the identity. The controls agree with the split on
each initial one-site charge distribution.

The N-minus-P **change** is positive for the 4 question and negative
for 5. Both signs survive .003 additional error per total price.
For the positive bit, .0002 additional error per charge mean suffices
to resolve both N charge changes. These budgets include the finite
delay allowance below. No sampling precision is inferred.

## Why the sign holds for every charge phase

Write $\rho$ for the first delayed preparation and $F$ for the detector
score pulled back through the second delay, each at the intervention
boundary. In the [checked singlet representation](../row_13/README.md)
each layout $i$ has five colour coordinates. Form

$$
C_{ij}=\operatorname{Re}\operatorname{tr}(F_{ij}\rho_{ji}),\qquad
L=\operatorname{diag}(C\mathbf1)-C .
$$

Averaging unit phases $z_i$ and their conjugates, each acting identically
on all five colours, changes the score by exactly $-z^\dagger Lz$.
Copying a sharp partition with indicator columns $b_k$ changes the mean
by $-\sum_k b_k^T L b_k$. Thus a binary copy gives $-2b^TLb$, half
the change for flipping the sign of the yes sector. The test
independently propagates those flips between sweep lines. Arbitrary
layout phases are a mathematical control class. Their physical
implementation is an additional premise.

The constant column is null. On its orthogonal complement the lower
bounds before numerical and delay errors on **each** N and P are

| Score | Total | Electric | Odd | Centre | Minus rim |
|---|---:|---:|---:|---:|---:|
| Bound | .00095 | .00015 | .00072 | .000014 | .000040 |
| Norm cap $M$ | 25 | 12 | 13 | 1 | 2 |

For bound $s$ the test checks positive definiteness after subtracting
$sI$ and adding twice $s$ on the constant direction. Even reweighting
the two price components by nonnegative constants, at least one
positive, cannot change the sign. Every nontrivial unread layout
partition also lowers the centre charge and raises the rim charge.

**2b.** All seven [World records](../world/README.md) agree on
$r=(4,3,2,1,0,1,2,3,4)$ in contact units. No orientation within
equal-radius pairs is needed. Put
$B_i=\sum_j r_j\,1_{\{\text{label at }j=\ell\}}$ in layout $i$.
For $z_i=e^{it B_i}$ the even price has second derivative $-2B^TLB$
at zero. For $\ell=4$ this is −.9981 N and −1.7194 P. For $\ell=5$ it
is −1.7345 N and −.9998 P. The N-minus-P sign reverses even after the
curvature allowance $2\|\delta L\|\,\|B-\bar B\mathbf1\|^2$.
Coupling equally to every occupied seat gives a constant phase.

## Finite checks and interpretation

Use the [sweep residual assumptions](UNIFORM.md#finite-bound-and-replay).
For the split lottery $\|\rho_{\rm in}\|=1/252$ and
$\|\rho_{\rm in}\|_F=1/\sqrt{252}$. Put
$\epsilon=(2/(262144\cdot .0000239))^{12}$ and
$d=4.01\cdot .00002$. For input $X$, replacing a delayed channel by
diagonal averaging in the computed frame costs at most
$\epsilon\|X\|_F+d\|X\|$ in Frobenius norm. The first term bounds all
off-diagonal multipliers. Replacing the four basis factors one at a
time costs at most the frame error times $\|X\|$ per factor, allowing
norms up to 1.00002 for computed factors. This also holds for the
adjoint channel.

The errors for $F,\rho$ are at most $fM,h$ respectively with
$f=\sqrt{1260}\epsilon+d$ and $h=\epsilon/\sqrt{252}+d/252$.
Block Cauchy bounds each absolute row sum of the error in $C$ by
$\sqrt5 M(f/252+1.001h)$ using the exact delayed input and the
computed effect. Double that for $L$ to include the diagonal change.
Allow another $10^{-7}M$ for arithmetic including the factorization
residual. This gives $\|\delta L\|<.000004 M$.
Halving the delay width fails this certificate. For the displayed
means use the looser trace-norm allowance $2(.000121)M$ per reading
on any preparation. The cut limit six gives the electric cap and
eight active exchanges give the odd cap.

**Mass test.** If this price up to a positive scale and additive
offset were energy, the split were at rest and a kick gave pure
recoil with nonzero linear momentum response, the even cost would
rise to second order for positive inertial mass. These hypotheses
are incompatible for this class of impulses. Additive sector prices
cancel. This does not identify a translational kick, exclude internal
excitation changes, or price the intervention and calendar. The
[companion ambiguity](../baryons/REACTION.md) remains. A moving bound
object with separately calibrated common momentum and conserved
energy would test a different premise.

The receipt stores scores in hundred-millionths. Replay from the
repository root

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_14
python -B -W error -m "$p.recoil"
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_recoil"
~~~
