# How many outcomes suffice on one qubit?

[Physics Commons PC-009505](https://openrsi.foundation/openrsi-physics/commons/p/PC-009505/)
asks whether the jointly measurable subfamilies of qubit measurements
can be *any* finite downward closed family containing the singletons.
Yes. This answers [Andrejić and Kunjwal's conjecture](https://arxiv.org/abs/2003.00785)
and is **already known** from [Oliaei](https://doi.org/10.5281/zenodo.24528781).
The [Commons review of filing 6992](https://github.com/OpenRSI-Foundation/physics-commons/issues/6992)
specifically raises the worst-case growth in outcomes. We give a bound
for that further question. We claim neither priority for existence nor
optimality of the bound.

**Result.** Suppose the admissible subsets of $n$ labels are specified
by $h>0$ nonnegative weighted threshold tests, all of which must pass.
There are real rational qubit POVMs realizing this family, with at most
$2\lceil h/2\rceil + d_i$ outcomes on label $i$, where $d_i$ is the number
of tests using that label. In particular the worst case needs at most

$$2\left(2^n / 2^{\lfloor\log_2(n+1)\rfloor}\right)+1
= O(2^n/n)$$

outcomes per label. This improves the order of the worst-case upper bound
obtained by counting maximal faces and applying Oliaei's one-outcome-per-face
bound. The middle layer has order $2^n/\sqrt n$ maximal faces. For particular
families use the smaller bound. For example forbidding $m$ disjoint pairs
gives $2^m$ maximal faces but needs at most $2\lceil m/2\rceil+1$ outcomes
by our construction. A calibration allowance for independent errors is below.

## Which of these measurements can a buyer actually make?

The [three-sign experiment](clock/README.md) gives a separate necessary and sufficient condition for implementing a whole list of affine responses on a repeatable source with the count of writes retained. It gives a sharp common contrast and a [seven-question comparison](clock/PUBLIC.md) for dependence between writes. [Withholding the count](clock/COUNT.md) permits a broader simulation. These are tests of the calibration premises of this construction.

## From the family to tests

Write the passing condition as $s_j(S)=\sum_{i\in S}w_{ji}\le 1-\mu$
for every row $j$, with each failed test giving $s_j(S)\ge1+\mu$.
For finitely many subsets one can move thresholds between adjacent sums
and approximate weights by nonnegative rationals, retaining strict gaps.
Use rational $0<\mu\le1$. Every weight is at most $1-\mu$ by the
singleton condition. With no exclusions give each label the single effect $I$.

Here is the covering argument from
[On Covering Codes and Upper Bounds for the Dimension of Simple Games](https://arxiv.org/abs/1609.04960)
in the convention needed here. Cover the minimal excluded sets by
radius-one Hamming balls and assign each to one such ball. Within one
nonempty group they are incomparable. Hence they consist of the center alone,
some one-element extensions of the center, or some one-element deletions.
These are all sets made of a common core and any $k$ elements from a
disjoint pool of $d$ elements. For a singleton group take the whole set as
core and $d=k=0$. Otherwise take the intersection as core and the rest of
the union as pool. Then $k=1$ or $d-1$.

Give core elements weight $b=\max(1,d)$, pool elements weight one and
others weight zero. The sum reaches $T=b|\mathrm{core}|+k$ precisely when
a group member is contained. Missing even one core element precludes
reaching $T$ (for a nonempty pool $k\ge 1$). Divide by $T-1/2$.
One may use $\mu=1/(2n^2+1)$ as $T\le n^2$.

For $p=\lfloor\log_2(n+1)\rfloor$ take centers with XOR of the selected
indices among $1,\ldots,2^p-1$ equal to zero. This linear map has rank
$p$ as the indices include the binary basis. Every nonzero XOR can
be canceled by flipping that index. Thus $h\le 2^{n-p}$, giving the bound.
The quantum step below works with *any* such system of tests.

## A common coarse measurement and distinct clicks

Let $r=\lceil h/2\rceil$. Use $2r$ real rank-one projectors $P_l$,
one for each direction $(1,a)$ and $(-a,1)$ for $a=1,\ldots,r$.
Assign each test its own direction, leaving one unused if needed.
Their sum is $rI$. Squared sines of distinct directions are at least
$\gamma=(1+r^2)^{-2}$ by the integer determinant. Put

$$\delta=\mu\gamma/(64r),\qquad
G_l=((1-\delta)P_l+\delta I/2)/r.$$

For label $i=1,\ldots,n$ and each active test $j$ with $w_{ji}>0$,
replace $a$ in its direction by $a+i\delta/(8n)$ and write $R_{ji}$
for the resulting projector. Split outcome $G_j$ into a click
$C_{ji}=w_{ji}R_{ji}/r$ and the remainder $G_j-C_{ji}$.
All other coarse outcomes stay intact.

The projector change has norm at most $\delta/8$ by the sine formula.
The squared sine between $R_{ji}$ and $P_l$ for $l\ne j$ is therefore
at least $\gamma/2$ by testing the change against $P_l$.
Within test $j$ two distinct click directions have squared sine at least
$\kappa=(\delta/(8n))^2/(1+(r+1)^2)^2$, again by the determinant.

For an admissible subset form a parent separately at each coarse outcome.
Give each active label its own single-click cell with effect $C_{ji}$.
All others report the non-click outcome there. Put the residual mass in
the all-non-click cell. The residual times $r$ is bounded below by
$(1-\delta-s_j)P_j+(\delta/2-\delta/8)I\ge0$.
Unused directions require no split. The marginals are exactly as prescribed,
including for singletons, so all effects are valid.

## A test against every possible parent

Fix a failed row $j$ and any anchor label in $S$. Write $H_l$ for the
anchor's measured coarse effects and $C_i$ for the measured clicks in
this row, summing only over active labels of $S$. Write $R_i=R_{ji}$.
Define $A=4/\gamma$ and $D=A+2(n-1)/\kappa$. Any jointly measurable
tuple with these outcome names must satisfy

$$\sum_i \operatorname{tr} C_i
\le \operatorname{tr} H_j
+ A\sum_{l\ne j}\operatorname{tr}[(I-P_l)H_l]
+ D\sum_i\operatorname{tr}[(I-R_i)C_i].$$

Indeed for two rank-one directions $U,V$ with squared sine at least $b$,
$(I-U)+(I-V)\ge (1-\sqrt{1-b})I\ge bI/2$.
In any joint cell of positive effect $K$ with $t\ge1$ clicks count one
copy of its trace against the anchor if its coarse outcome is $j$.
Otherwise charge one copy to the anchor and one selected click using
the two-direction inequality with $b=\gamma/2$ and multiplier $A$.
For the remaining $t-1$ copies use all $\binom t2$ click pairs and
$b=\kappa$. Each click participates at most $n-1$ times in that cell.
Summing positive terms proves the inequality. Other labels' coarse
reports need never equal the anchor's. Every term is an outcome
probability on a specified pure qubit preparation or twice a probability
on the maximally mixed preparation.

For the design the left side is $s_j/r\ge (1+\mu)/r$. The right side
is at most $1/r+A\delta$, since every click has zero orthogonal response
and each anchor leakage is $\delta/(2r)$. This rules out every parent.

## Independent calibration errors

For each nominal effect $M_i(x)$ put $p_i(x)=\operatorname{tr}M_i(x)/2$.
Aim at $(1-\eta)M_i(x)+\eta p_i(x)I$ and allow arbitrary Hermitian
errors $\Delta_i(x)$ summing to zero per label, with operator norm at
most $\epsilon p_i(x)$. Choose

$$B=(n+1)/r+A+Dn/(2r),\qquad
\eta=\mu/(8r B),\qquad \epsilon=\eta/n.$$

For a face use $1-\eta$ times its parent plus independent noise
$\eta I\prod_i p_i(x_i)$ and the correction
$\sum_i\Delta_i(x_i)\prod_{k\ne i}p_k(x_k)$ over the labels in the face.
This gives the required marginals and remains positive by $n\epsilon\le\eta$.

On a failed row the left side stays at least $(1-\epsilon)s_j/r$.
The right side is at most
$(1+\epsilon)/r+A(\delta+\eta+\epsilon)+D(\eta+\epsilon)n/(2r)$
by the trace and pure preparation error bounds. Since $s_j\le n$,
the total cost against the nominal gap $\mu/r$ is at most
$A\delta+B(\eta+\epsilon)<\mu/r$. The exclusion persists even with
full-rank effects. Applying this to experimental data requires calibrated
qubit preparations and error bounds including sampling uncertainty.

## Observer records as a design input · 2a

Use the [one-unit experiment](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/one_unit/README.md)
at H = 662999 or 1728345. In each price arm take the eight archived commands
at both placements. At each turn H reports the parity of intake before
the outgoing triple, since the preceding triple. For +2 use turns 31–38
and for +9 use turns 39–46. Ask which sets of positions exhibit *every*
binary answer string among the sixteen records. Use those sets as the
requested compatibility pattern. Index positions from zero.

| Arm | Admissible sets including empty | Minimal exclusions | Tests used | Largest outcome count |
|---|---:|---:|---:|---:|
| +2 | 19 | 20 | 6 | 12 |
| +9 | 22 | 20 | 6 | 11 |

Positions 0 and 2 together fail the coverage test at +2 and pass at +9.
These are finite observations about the chosen books. The raw bits can
all be read together. The transfer uses the observed family as a design
requirement for a **separate supplied qubit apparatus**. Realizing its
effects on the repair law remains open. The theorem requires no assumption
that incomplete classical coverage implies quantum incompatibility.

Run `python3 -IBS check.py` in this directory. The [replay](check.py)
checks the archive digest, both tables and all 126 labeled families on
one through four labels using rational matrix and witness bounds.
