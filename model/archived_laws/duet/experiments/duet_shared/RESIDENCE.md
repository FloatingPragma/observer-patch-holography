# Can one local clock replace the second signature?

**One bit suffices at exact probabilities. Keep both payment
signatures at the precision of the archive.** At home 13 ask
whether its residence clock ever ticked. Compare that answer
with the final recipient on the same release. The comparison
identifies all thirty launch weights in principle. Inverting
its frequencies can amplify errors by about 6,100 in Euclidean
norm. With both signatures the worst factor is less than three.

[Reading](residence.py) · [Local answers](residence.json) ·
[Rank and error checks](residence_rank.py) · [Tests](test_residence.py)

The [Duet residence experiment](../../openwave/SPLIT_EXIT.md)
uses known launches and mean residence times at 13 and 0 to
predict work in another preparation. Here the **launch mixture
is unknown**. Keep the final recipient matched to 13's answer,
even on trips where 13 has no marks. The two designated totals
in the [signature experiment](SIGNATURES.md) lost the name of
each holder. These are different detectors.

## 1 · When does home 13 see a mark?

Use the twenty homes with upper hands after the booked split
on an edge. Test Duet and experimental Duet Shared separately.
Start the free window with two halves and end at first reunion.
Count every local ready answer while holding a half, including
departure and excluding arrival. A mark implies that 13 held
a half. Conversely, if 13 ever holds a half, it must approve
departure or the final payment. Thus a positive count records
exactly a visit, including occupancy at launch. No comparison
of distant clock readings is needed. The window and publication
of reports are supplied. The final law remains open.

## 2a · Predicting what 13 sees

Use the [payment matrix](RIM.md) $H_z$ on the 190 separate
placements and the terminal rates $B$. Write $Q=H_z^{-1}B$.
For the probability of a given recipient **and no mark**,
delete the rows and columns containing 13 from $H_z$ and the
same rows from $B$. Keep every remaining diagonal unchanged.
Indeed, a step onto 13 spends probability without contributing
to this outcome. Solve and put zero in the deleted rows.
Call the resulting matrix $V$. The joint response is
$[Q-V,V]$ restricted to adjacent starts.

Check two events, any mark and a mark with the final payment
received by 13 or one of its three neighbours. Condition the
predictions on the opening edges actually used. This is a
retrospective check on three archives. The choice of events
preceded counting these outcomes. Use the two-sided Hoeffding
radius $\sqrt{\log(12/.05)/(2n)}$ for six comparisons.

| Preparation | Releases | Mark | Predicted fraction | Mark and nearby | Predicted fraction | Radius |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Duet Watch and Balanced | 240 | 98 | .40641 | 37 | .14656 | .10686 |
| Duet adjacent | 3,072 | 1,280 | .41190 | 492 | .14986 | .02987 |
| Duet Shared adjacent | 3,072 | 1,181 | .40099 | 446 | .14605 | .02987 |

All six errors fall inside these bounds. The first row uses
the original [residence reader](../../openwave/split_exit.py)
on the two Duet archives. For the other rows we checked the
local bit against the opening and subsequent paid arrivals
on every run of the [two adjacent panels](FACE.md).
These checks test the stated event probabilities. They have
little power to resolve individual launch weights.

### Why the joint response has rank thirty

A floating solve proposes the two matrices. The
[certificate](residence_rank.py) rounds each entry in units
of $10^{-12}$. The alternating series for $z$ through orders
seven and eight puts it within one such unit of the rate
used for verification. Shared uses one exactly. At that rate
the residual in each equation is at most twelve units.
Changing the rate back costs at most three more, two from
the diagonal and one from the right hand side.

On the shells of separation one to five, the vector with
values $(20,28,33,35,36)/6$ satisfies $H_z u\ge\mathbf1$
for $z\ge19/20$. Removing placements only increases this
lower bound on the retained rows. Both inverses are
nonnegative by the stopped walk representation, so their
largest row sums are at most six. Thus the joint matrix has
entrywise error at most $180\cdot10^{-12}$.

For the resulting 30 by 40 matrix $J$ take a proposed right
inverse $D$ rounded to millionths. Using integers the program
checks that the largest absolute row sum of $JD-I$, plus
$180\cdot10^{-12}\sum_{ij}|D_{ij}|$, is below .01.
The exact product is therefore invertible. This establishes
rank without imposing a numerical cutoff. The smallest
singular values of the joint response, about .00016351 on
Duet and .00016477 on Duet Shared, are numerical estimates.
They explain the poor stability of this inversion.

## 2b · What changes with both signatures?

Now withhold the residence mark. Read the edge of the final
payment from the two participants. Use the same Schur
complement $S$ as in the [work inversion](../../openwave/SPLIT_EXIT.md).
For adjacent openings the full response on closing edges is

$$
P=2z(S+2zI)^{-1},\qquad P^{-1}=I+S/(2z).
$$

To see the size of the possible error, let $C$ give the
moves from contacts to nonadjacent pairs and $D$ the
nonadjacent block of $H_z$. Then $S=4I-CD^{-1}C^\mathsf T$.
There are four nonclosing moves from a contact, all to
nonadjacent pairs. The graph energy gives $S\ge0$. This
already bounds the inverse norm by $1+2/z$. For a sharp
bound, eliminate positive diagonal pivots from
$(3822/1039)I-S$ over the rationals. Twenty-five pivots
leave a five by five zero matrix. The five differences hidden
from the [two totals](SIGNATURES.md) span exactly that kernel.
The largest amplification of Euclidean error is therefore
$1+1911/(1039z)$, about 2.898 or 2.839 respectively.

### Estimating the opening weights

Pool by apparatus arm within each law, 1,536 runs per row.
Estimate all thirty launch probabilities by applying $P^{-1}$
to the closing edge frequencies. Only after inversion, sum
over each ten-edge class and compare with the supplied
[mixture weights](FACE.md). Keep the signed estimates even
when noise pushes them outside the probability interval.

| Law and arm | Caps | Ring | Spokes | Error across thirty weights | Bound |
| --- | ---: | ---: | ---: | ---: | ---: |
| Duet belts | .504 | .539 | −.042 | .0652 | .2530 |
| Duet spokes | .001 | .001 | .998 | .0519 | .2530 |
| Duet Shared belts | .528 | .485 | −.013 | .0752 | .2478 |
| Duet Shared spokes | −.005 | −.048 | 1.053 | .0588 | .2478 |

The belt targets are about .522, .478 and zero. The spoke
targets are zero, zero and one. For each class multiply its
indicator by the inverse response. Its thirty values have
range $r$. The simultaneous bounds
$r\sqrt{\log(24/.025)/(2n)}$ for the twelve estimates are
between .116 and .138. All include the targets. In each law
the spoke fractions separate the two preparations whose
individual pooled clock rates agree.

For the four vector bounds use the Euclidean norm of the
closing frequency error. The sum of coordinate variances is
at most $29/(30n)$, bounding the mean norm by its square
root. Replacing one trial changes the norm by at most
$\sqrt2/n$. The bounded differences inequality adds
$\sqrt{\log(4/.025)/n}$ to the mean bound. Multiply by
$1+2/z$ for the final column. The bounds leave many possible
individual edge weights.

Agreement on the source distribution is a finite result about
these reports. The visit bit uses no tick duration. Neither
measurement establishes proper time, a gravitational source
or a particle mass.

## Replay

Run at the repository root.

~~~sh
python -m model.candidate_laws.duet.experiments.duet_shared.residence
python -m model.candidate_laws.duet.experiments.duet_shared.residence_rank
~~~

The first program checks the Duet payment projection against
the [Watch and Balanced manifests](../../openwave/row_04/pair.py).
Their SHA-256 values are
`8e3019319e1651d1c2a5158a3c85cd02e19f69da9ee43b8ccdd24e7df2e896ad`
and `54a6cd00b44ab622e3fda06e3d79b886de149ca7ed4aa730941a30c0aa9af842`.
The other 6,144 bits use the [adjacent manifest order](RIM.md).
The bit file has SHA-256
`da57a8abc3d63875fa29e83fb5de8f849f24c12cecaa7e33d2a71f9ea790c0df`.
Add `--adjacent FOLDER` to the first command for the original
ring and face packet check. The second program checks both
inversions and prints estimates and bounds.
