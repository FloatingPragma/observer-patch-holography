# Can external witnesses separate the field price from the cost of a pair?

Two witnesses predict the work of moving one occupation between
the same two homes on two different paths. The endpoint readings
agree on both paths. The work can differ. The difference measures
the cost per additional electric link. A second subtraction removes
the coupling of the field to the changed endpoints. What remains
agrees with an independent transfer in the neutral weak channel.

These are finite predictions for a held pair and a specified
field preparation. The paths name the links changed by the
controller. Counting them supplies no physical distance or
evidence of free propagation.

## A change outside the witnesses

Use the [settled word](README.md) with zero flux. At A, the first
neighbour of 0, select the corner ring missing 0. Start at A and
call the home two steps along that ring B. Let D be B's neighbour
outside the ring. At Level 1 the two paths are
$16\to19\to17$ and $16\to12\to15\to14\to17$, and D is 29.
The [calculation](routes.py) checks the contact sets at each level.
Among the ring homes, 0 touches only A and D touches only B.

Move one occupied mode at A into an empty opposite-parity mode
of the same component at B. Use the first spin at A and the
second at B. Raise each oriented link along the chosen path by
the transported residue $p$. This preserves Gauss at all homes.
The five trials use the [two charge assignments](TRANSFER.md).
All transfers are prepared. The preparation can use an even
hopping operator dressed with the path of link shifts, together
with its adjoint. On the two selected words this implements a
rotation. It requires a coherent controller along that path.

In separate batches prepare the two arms of the original and
transferred word in equal superposition, use the diagonal
comparison during exposure, and undo the rotation with either
quadrature. These two global interventions must include the
link shifts. They read the work difference as a phase on the
0 clock. Their duration standard, coherence and phase correction
are inputs. Withhold these results until after the prediction.

## The local prediction

Calibrate [occupation comparisons](OCCUPATIONS.md) on the two
stars centred on A and B while the other endpoint is unchanged.
Use the external receiver as the first witness on each star.
For the unknown preparation use **only** the ten parity and nine
move comparisons at 0 and D. The two tick durations in the
calculation are 0.011 and 0.0125. Their ratio comes from the
ordinary bare reading of the first colour. Neither tick value
enters the [reader](route_reader.py).

Let $f$ be the electric price of a single changed link. At each
endpoint the field share is $f/2$. For the external witness its
weight is one third. This adds $f/2$ to $R$ in the two local
response equations. The combination reading the population
change $e$ cancels this common contribution. Test the twenty
single-slot alternatives, one missing or one new occupation.
Demand opposite signs and the same component. This recovers
the slot $j$ and its sign at each end under the single-transfer
hypothesis. Use the [signed link record](TRANSFER.md) to check
a residue. The price alone leaves opposite charges tied.

For every probe $i$ of a different component, let $d_i$ be
the observed change and $d_{ij}$ the standard for a reversal
of slot $j$. Their ratio gives

$$
 d_i=\frac{2\lambda t_x}{3}M_i(M_j+f/2),
 \qquad t_x f=B_{xj}(2d_i/d_{ij}-1).
$$

Intersect the intervals from all these probes at both ends
after tick conversion. Separately compute the two material
contributions from the inferred changes using the occupation
formula. Call their sum $P$. For a charged component a single
isolated term in $P$ would change Gauss at fixed flux. Only the
full transfer is prepared. The assignment of separate costs
uses the stated normal ordering and energy convention.

### Predict both withheld phases

Let $M$ be the common mixing, $S$ the sum of the ten mixings
and $L$ the number of changed links. The changed homes are
nonadjacent, so their material terms add. The electric profile
$F$ has $f/2$ at each endpoint and $f$ at each interior home.
Each row of $G=I+\mathrm{Adj}/3$ sums to two. The initial local
trace is $-S$ and its change is $M$ at each end. Both paths give
$(GF)_A=(GF)_B=5f/6$. The entire field contribution follows
by expanding $\sum F-\lambda k^\top GF$. Thus

$$
 W_L=P+L f(1+2\lambda S)-\tfrac53\lambda M f .
$$

Convert to tick units with the calibrated $c=\lambda/t_0$.
The two measured costs alone would give an intercept biased
by the last term. Correct it using the independently inferred
price and mixing. The two determinations of $P$ to compare are
then the predicted endpoint sum and
$2W_2-W_4+5\lambda M f/3$.

## What the comparison can distinguish

On Level 1 with $\lambda=1/256$ the charged weak transfer gives
the following predictions, in units of the 0 clock.

| Reading | Calculated value |
| --- | ---: |
| Two links | 1.002350 |
| Four links | 1.181822 |
| Cost per added link | 0.089736 |
| Correction to the intercept | 0.004949 |
| Material pair | 0.827826 |

For the neutral weak trial the field cost is zero. Its total
is the same material sum because the declared two weak modes
share their mixing and transport. This is a falsifiable relation
for these preparations. The equality of their bare parameters
is supplied. With the global assignment all five route
differences vanish. At zero coupling the external inference
withholds its answer.

For one choice of component the two calibrations, ordinary
and changed readings, and both withheld phases together use
47444 signed means. The [phase design](CLOCKS.md) through
$2^{28}$ gives 80329 independent repetitions per mean for
joint risk 0.01. The [tests](test_routes.py) reverse the
transfer, compute both costs using the full occupied blocks
and field, change a receiver's data and omit the correction.
At all four levels and both positive couplings the uncorrected
intercept misses the predicted material interval for each
charged component. Nothing in this subtraction identifies
a one-particle mass, an independently calibrated proper time
or a Standard Model species.

## Can an observer split the answer into two isolated energies?

There is an exact ambiguity. Compare the declared generator
with $H+\nu Q$, where $Q$ is the sum of the signed integer
charges of the occupied modes, in the chosen electric basis.
Keep the same links, settings and routing. Each component
number commutes with this generator and the original one.
Every coherent comparison used here has the same total $Q$
on both arms. The parity probes preserve it at each home and
the nine moves have zero charge. The path transfer preserves
it across both ends together. Thus the extra phase is common
within each comparison, for any real $\nu$.

In the energy convention with the extra term a vacancy of
charge label $p$ contributes $-\nu p$ more and a double adds
$+\nu p$ more. The pair sum, the field subtraction and all
the predictions above stay fixed. The [control](test_routes.py)
checks the cancellation on all allowed fixed words and on
every component. This leaves even a half-pair assignment in
need of a physical justification. The argument applies to
these charge-preserving instruments. The cyclic Gauss condition
alone fixes a residue, so it does not assert an integer
superselection rule for all possible controllers.

The [three-pair comparison](individual/README.md) keeps
integer charge fixed and measures a sum at each home.
The same analysis tests the additional preparations that
can resolve the linear shift with a cyclic reference.
