# Do the outgoing payments carry an independent transverse response?

**2a · A signed comparison on the full settled L0 sector.** A pair of
observers can predict the mean signed payment from their occupancy
and their joint ready answers. This prediction holds with any finite
number of reserve halves and arbitrary hands. A nonzero sum of signed
payments around a face can appear when the observers use separate
clocks, even for the original one-half pulse. Reversing the choice of
clock reverses that apparent circulation in the small controls below.
The expected signed payment accumulated over the first m local marks,
divided by m, tends to zero for every initial hand on this sector.

[Executable](circulation.py) · [Receipt](circulation.json). Reproduce
from the repository root with

~~~sh
python -m model.candidate_laws.duet.openwave.circulation
~~~

The receipt gives finite branch probabilities and matrix expectations,
without random sampling or a modification of the native instrument.
The scope is all-single loads with every face stable. This includes the
[direct strict release](OUTGOING.md) that leaves two free reserve halves.
All later signed seam readings remain unchanged. Quiet hand turns,
readiness comparisons and reserve transfers continue freely.

## 1 · Remove the clock bias on a matched comparison

At the ends of an oriented contact x→y record the incoming surplus
$n_i=2Q_i-6$ for each participant. Consider a native reserve question on
this contact, with its freely chosen donor equally likely to be either
end. Let $R$ be one when both participants answer ready and zero
otherwise. Let $J=1$ on a transferred half from x to y, $J=-1$ on the
reverse transfer, and $J=0$ whenever no transfer occurs. Put
$u_i=\mathbf 1_{n_i>0}$.

The pair can match its two reports even if a floor check blocks the
payment. The native measurement preceding the floor check is the same
for either donor. For any prior history and any hand preparation, let
$p_{xy}$ denote the probability of both ready on that question. This is
the expectation of the product of the native readiness effects, with
all outcomes accounted for. Thus

$$
\mathbb E[J]=\tfrac12p_{xy}(u_x-u_y),\qquad
\mathbb E[J\mid R=1]=\tfrac12(u_x-u_y).
$$

The direction is chosen before the measurement in the implementation,
so the first expectation sums its two settings. Its predictions require
no identification of the hand or its phase by the participants. In
particular the actual local score

$$Z=2J-R(u_x-u_y)$$

has zero conditional mean before the donor and the answers are drawn.
Its conditional second moment is $4p_{xy}$ if both have surplus,
$p_{xy}$ if just one has surplus, and zero otherwise. A record with
nonzero instantaneous $Z$ is allowed. Summing $Z$ along the actual
reserve questions of a home gives a martingale. The same assertion
holds through any specified finite number of that home's own ready
marks, including its terminal event. For any fixed finite total work,
every touched home's ready probability has a strictly positive lower
bound from its maximum price. The waiting time to the designated
marks has finite mean, giving the required integrability for this
stopping claim.

For a repeated common opening, sum the five matched joint-ready means
around a face. They telescope to zero. At different moments their
occupancy differences need not telescope. The local score $Z$ is still
valid on the actual histories, without simultaneity. The normalized
comparison fixes only the mean of this current, not the realized loop
traffic or the distribution of correlations.

### Native controls

Use face 0 with its oriented contacts 2→1, 1→0, 3→2, 4→3 and 0→4.
Prepare the all-single opening with signed seams zero. For each tested
contact retain the first question at either endpoint when it is a
reserve question between them. Other first questions count as misses.
Both donor settings and all four readiness combinations are summed.
Its address match has probability .016 on this graph, independent of
the readiness answers. Unrelated earlier proposals cannot change the
participants' incoming readings. Each row below sums the five
conditional means from these matched preparations, in units of a half
per question.

| Opening on the face | Raw mean sum | Per tail ready | Per joint ready |
| --- | ---: | ---: | ---: |
| One half at 2, all upper | 0 | +.01502049 | 0 |
| Same half, home 1 now in $e_0$ | −.06973826 | −.05866987 | 0 |
| Two halves at 2, one at 1, all upper | +.01421492 | +.02957884 | 0 |
| Same three halves, five distinct coherent hands | +.02140977 | +.03271552 | 0 |
| Empty, same coherent hands | 0 | 0 | 0 |

The native readouts check every branch, including blocked directions
and the predicted centered variance. The receipt retains full address
and answer weights. The unnormalized current can therefore have a
transverse component on the contact graph. Variable readiness is
sufficient to produce it, even with arbitrary hands confined to the
upper doublet when multiple halves are present. For the single half
and all upper hands, DISPERSION's vanishing raw loop drift holds on a
common opening. It cannot be extended to the entire settled sector.

## 2 · Different observers' clocks can give different loop totals

The previous result uses matched first questions. Now let each end
count its very first local ready **load** mark after release. Its
waiting partners count toward the proposal history but a local ready
still ticks. Each observer counts all actual payments across the
specified contact through that mark. It can do this from its own
record. For a face, later compare the five local counts when either
all five tails or all five heads provide the clock on their contact.
The two selections describe different stopping events.

Take the original upper one-half pulse at home 2. Also take the two
halves at 0 and 1 directly following the strict comparison there, with
both work tags 3 and both phase tags 4 and setting 0. This branch has
positive probability .44631579 conditional on the setting. Its static
signed edge costs one work unit. The comparing observers can identify
the source and the subsequent payments by the shared strict and
transfer events. For the clock calculation, use the resulting placement
and upper hands as a controlled opening. Each home starts its count on
its first subsequent question. Applying this preparation directly to
remote observations during a free cancellation would require a separate
record correspondence.
The original outgoing experiment includes the random delay before
strict and is a separate response.

For either upper preparation the state needed for the payment reader
is the unordered placement $x$. All readiness probabilities at i
are exactly $r_i(x)=\exp[-\beta(3+n_i/2-\gamma)]$. The directed
payment rate, per proposal, is $r_i r_j/600$ when $n_i>0$.
The reverse on the next placement has the same rate. Write $L$ for
the corresponding weighted placement Laplacian. For contact a→b
the signed payment expectation per proposal is the function
$j_{ab}=r_a r_b(u_a-u_b)/600$.

Receiver i's ready load mark has rate $h_i(x)=.065 r_i(x)$ and
never changes a placement. The entire expected signed count through
its first mark, starting from x, solves the first-step equation

$$v^{(i)}_{ab}=(\mathrm{diag}(h_i)+L)^{-1}j_{ab}.$$

This sums every transfer and every waiting opportunity. It does not
identify proposals with elapsed time. The receipt computes the 20
and 210 placement kernels and the five equivalent matrix solves.

| Opening | Sum on tail clocks | Sum on head clocks | Common stopping reference |
| --- | ---: | ---: | ---: |
| One half at 2 | +.0006851071 | −.0006851071 | 0 |
| Two halves at 0,1 | +.0007603407 | −.0007603407 | 0 |

The common stopping reference sums all edges at the first ready load
mark of home 2. Its calculation uses the joint continuation. A
corresponding cut in the delivered records still needs identification.
It has zero expected loop count because the face sum of the five
$j$ functions is zero at every placement for these two preparations.
The other columns use only the respective endpoints' own counts.
Their clock-dependent contrast is a positive control against inferring
circulation from separately stopped local rates without matching
clocks. It supplies no physical cycle time and no independent field
amplitude. Actual sampled totals can also be nonzero because of
payment fluctuations.

## 3 · Stationary reciprocity for all settled hands

The native instrument gives a stronger long-count prediction, without
assuming that all hands share a score or that the placement process is
Markov on the price labels alone. Fix the total number $N$ of surplus
halves. All settled placements are finite in number. Use a positive
weight at each placement, on the full tensor product of the twenty
hand codes,

$$ B=e^{-\beta G},\qquad T_x=B^{\otimes20}.$$

Here $G$ is the hand-score operator in the native readiness frame.
This weight is an algebraic stationary reference used in the proof.
The finite comparisons use the preparations given above. The
native ready and wait operators satisfy

$$M(Q)B M(Q)^\dagger=e^{-\beta Q}I,
\quad W(Q)B W(Q)^\dagger=B-e^{-\beta Q}I.$$

Consequently a quiet turn acts on a scalar ready output, a stable
face leaves the complete measurement unchanged on summing answers,
and a reverse payment on the new placement has the very same joint
ready operator as the forward payment, since the two prices have
unchanged sum. Blocked payments remain at their placement. After
summing the two equally proposed donors, incoming weights replace
outgoing weights exactly. The averaged native channel $C$ on hand
operators indexed by placement has the faithful stationary weight
$T$. The calculation checks the factor identities and reverse operators
at several prices. The identities for every finite price follow from
the exponential form, including its complex ready phase.

Stationarity of this reference alone does not exclude a different
stationary current. Suppose $F$ is fixed by the adjoint $C^*$. For
all branch operators $A:x\to y$ (including proposal amplitudes),
trace preservation gives

$$\sum_{A:x\to y}(F_y A-A F_x)^\dagger(F_y A-A F_x)
=(C^*(F^\dagger F))_x-F_x^\dagger F_x.$$

Sum traces against $T_x$. Stationarity makes the right side zero,
and the full rank of $T$ forces each intertwining identity
$F_y A=A F_x$. Hence $F T$ is a stationary family. The fixed spaces
of a finite channel and its adjoint have equal dimension, and $T$
is invertible. Every stationary family thus has that form. Every
allowed payment has an invertible diagonal ready operator commuting
with $T$, and all placements communicate by the native half-unit
moves. Taking the trace of the intertwining identity against $T$
after canceling the invertible operator shows uniform placement
weights for every stationary preparation.

For a particular payment $A:x\to y$, its stationary branch
probability from $F_xT_x$ equals the reverse one from $F_yT_y$:

$$\mathrm{tr}(A F_xT_x A^\dagger)
=\mathrm{tr}(F_y A T_x A^\dagger)
=\mathrm{tr}(F_y T_y A^\dagger A).$$

The reverse branch uses that same $A$. Thus every stationary
family has zero signed current on each contact, even with arbitrary
stationary hand coherences and price correlations.

### The prediction in observer counts

The preceding stationary proof uses a proposal-indexed channel for
analysis. Let i instead record only its own ready marks, including
those with waiting partners. Decompose the channel as $C=R+S$, where
$R$ includes the branches carrying i's mark and $S$ the others.
Every preparation has a uniform positive lower bound on the next
proposal giving that mark on the finite fixed-$N$ sector. The channel
from one marked boundary to the next is therefore

$$K=R(I-S)^{-1}.$$

If $Y$ is stationary on these marked boundaries, put
$X=(I-S)^{-1}Y$. Then $RX=Y$ and $(I-S)X=Y$, hence $CX=X$.
Conversely a stationary $X$ yields stationary marked weights $RX$.
The mean accumulated signed crossing on a contact at i during an
interval between its marks is the signed one-proposal functional
applied to $X$. It vanishes by the pairwise stationary reciprocity
above, regardless of the normalization of $X$. The same argument
works if the mark is a question irrespective of answer, or one
selected class of ready questions at i with uniformly positive rate.

For any initial hand preparation the Cesàro means of the powers of
the finite trace-preserving marked channel converge to its stationary
space. Expected signed crossings accumulated over the first m local
marks divided by m therefore tend to zero. This proof concerns mean
counts of actual transfers on the named observer's history. It does
not require synchronized clocks, an identified proper time, or a
uniform convergence rate over different total work budgets. In the
upper control the one-mark resolvent also gives zero stationary
mean directly, with marked-placement weights proportional to $h_i$.

## The field and cancellation premises still open

The [scaled Maxwell construction](../../../../Lean/Screen/ScaledMaxwellStability.lean)
and [temporal field energy theorem](../../../../Lean/Screen/TemporalMaxwellEvolution.lean)
require paired electric and magnetic evolution through the Ampère
update. The settled signed edge can never supply a changing field in
this law. The transported reserve count obeys the exact conditional
comparison in section 1 and has zero stationary mean signed flux,
yet its raw transients and unresolved correlations can carry further
information. Quiet turns leave each hand at its own home. Readiness
admission can still correlate hands across a contact, so a coherent
or collective response in their histories remains a separate question.

For OW-08, the two released halves continue through ordinary reversible
payments. The new reader does not identify outgoing radiation or
conjugate elementary species. For OW-29, a raw circulation, particularly
one from differently stopped clocks, supplies no independent transverse
polarization. The measurements constrain the proposed identification
of the signed payment mean with such a field. Zero stationary flux
alone would be compatible with an oscillatory wave. An independently
identified propagating phase and transverse detector correlation, with
calibrated distances, would be needed to test another field reader.
Neither the component count, the paired Ampère update nor a light-speed
comparison on the same released preparation has been established.
