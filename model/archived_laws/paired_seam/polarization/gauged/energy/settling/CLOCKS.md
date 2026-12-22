# Can neighbouring clocks weigh a reversal in the filled word?

[Settling](README.md) provides the parity and counter readings.
Keep every occupation. On repeated preparations the observers can
read the local exchange contributions in units of one electric step.
A second comparison recovers the squared spin transport. No
numerical transport matrix or counter value goes to the reader.

Use the three homes $0,A,C$. At Levels 1 to 4 these are respectively
$(0,16,12)$, $(0,64,48)$, $(0,256,192)$ and $(0,1024,768)$.
A is the first contact of 0. C is the next contact around A.
A local flag starts each exposure at the prepared word. Each home
uses its own repeatable tick $t_x$ across the interventions, including
the loop change. The [calculation](experiment.py) supplies different
ticks to the emitter. The [reader](reader.py) sees phases and the
public intervention pattern.

## 2a · A single local phase

At $x$ put orbital $i$ into the equal positive superposition of
its ordinary and reversed $X$ words. Both have the same number
and electric charge. The observer reads two Pauli scores in this
ordered basis, $X$ and $-Y$, on separate preparations. A missing
or double occupation in the selected pair of modes scores zero.
All other degrees of freedom are spectators at preparation.

Let $\Delta_i$ be the reversed minus ordinary expectation of the
full generator. The initial slope of the second score per tick is
$\theta_i=t_x\Delta_i$. Indeed the payoff takes the input vector
into the orthogonal difference of the two words times $i$ up to
sign. In the commutator the two off-diagonal matrix elements cancel.
Leakage has zero first-order contribution. This identity holds for
the unfiltered release. Section 3 gives its finite-reading bound.

A controlled comparison instead evolves with the diagonal of the
same generator in the counter, occupation and electric basis. This
is a supplied change of instrument. Its terms are the recorded word
energies. It generates exactly $\cos(k\theta_i),\sin(k\theta_i)$
at shift $k$. The other modes stay occupied. The phases at long
shifts apply to this diagonal instrument alone.

### Eliminate the interaction contribution

Take a second arm with every other occupation reversed on the
star of $x$, leaving $i$ as the probe. For fixed counter and zero
flux all parts of the word energy involving $i$ are linear in
its sign or pair it with one other sign on the star. In particular
the hop term uses $[u_i\ne u_j]=(1-u_iu_j)/2$. The surrounding
reversal changes the sign of every pair contribution to the cost.
Thus for $M_i=|q|g_i$,

$$
 B_i=\tfrac12(\theta_i+\theta_i^{\rm rev})=2t_x M_i.
$$

This does not require the other components to have the same
exchange. The reported numbers below are for $M_i$, half the
bare reversal cost. They are distinct from the total dressed
cost on the ordinary background.

### Recover the scale without a transport calibration

In separate releases reverse only orbital $j$ on the neighbouring
home $y$. Write $d_{ij}=\theta_i-\theta_i^{(j)}$. For different
components the only cross term is the product of the two local
energies. If they share a component there is also an exchange
term proportional to the squared spin hop $W_{ij}$. Hence

$$
 d_{ij}=\frac{4\lambda t_x}{3}
       (M_i M_j+[{\rm same\ component}]W_{ij}).
$$

For a second standard, circulate one electric step on an oriented
incident face. The divergence is zero at every home. The price
per face home is $f=f(1)=1/2$ in transport units, two half shares.
Put $w_x=1+\#\{\text{neighbours on that face}\}/3$.
The electric cross term gives
$d_{iF}=\theta_i-\theta_i^{(F)}=2\lambda t_x M_i f w_x$.
The magnetic mean vanishes for either electric word. Thus for
distinct components

$$
 m_j=M_j/f=\tfrac32 w_x\,d_{ij}/d_{iF},\qquad
 \lambda f=d_{iF}/(B_i w_x),\qquad t_x f=B_i/(2m_i).
$$

Each $m_i$ entering the last expression comes from another
component's probe. The loop price defines the unit. Assigning
a conversion to laboratory energy would need another observation.
At zero coupling the field response vanishes and the reader
withholds the scale.

## 2b · What must a third home report?

With the two preparations interchanged, the mixed difference of
the four energies is the same at either end. Consequently
$d_{ji}/d_{ij}=t_y/t_x$. This equality needs only the same
settings and a resolved difference. Use the first colour and
the charged weak component on each of $0,A$ and $A,C$. Multiply
the two ratios and apply them to the neutral $B$ at 0. This
predicts the neutral $B$ at C without opening its readings.
Repeat with the charged roles interchanged. Test all five
same-component clock ratios and both directions on each edge.
The resulting ratio of the C tick to the 0 tick includes $19/22$.

Finally solve for $W_{ij}/f^2$ from the same-component responses
using $m_i$, $t_x f$ and $\lambda f$. Two target spins give two
separate answers. This predicts what the [transfer
instrument](TRANSFER.md) can resolve. A response depending only
on the source's scalar energy would miss the extra exchange
term in the same-component reading. The controlled clocks cannot
distinguish the electric and global assignments. In the diagonal
means the transport phases have cancelled.

At $\lambda=1/256$ all four spheres give the charged weak
contribution between 35.9995 and 36.0005 steps. At $1/4096$ the
reading lies between 23.993 and 24.007. The [checks](test_reader.py)
compare every local cost on Level 1 to full word expectations,
test both orientations, bias the two readouts in opposite
directions and corrupt the withheld reading. Matching clocks
here assume instrument stability across releases. Unknown
setting-dependent exposures can trade against the phase rates.
This comparison does not fix a proper-time metric.

## 3 · Finite precision

**Controlled readings.** Use 24 shifts $1,2,\ldots,2^{23}$ by
doubling. On each independent signed score allow absolute
mean error 0.02. An angle read from the pair lies within
$\arcsin(\sqrt2\,0.02+10^{-11})$ of its true value, by the
tangent to the error disk. The [phase reader](phase.py) starts
on the supplied $(-\pi,\pi)$ branch, keeps the compatible turn
at each doubling, intersects the intervals and rejects ambiguity.
Any compatible fit differs from the true phase by at most twice
the angular error divided by the last shift, plus rounding
allowance. This enlarged interval enters all the predictions.
The settings use $t_0=0.011,t_A=0.0125,t_C=0.0095$ in generator
units. For 7920 signed means, Hoeffding's inequality and a
union bound at risk 0.01 give 71378 independent repetitions per
mean. The output is a forecast at this precision.

**Unfiltered release.** Here the same initial slopes are
inferred by a different operation. With uniform counters ignore
additive constants. On the deposited spheres the largest
transport squared row norm is below 28. The [local bound](../COUNTERS.md)
gives $\|K_x\|<160$ and the one-body trace norm is below 320.
With $0\le G\le2I$, the norm of the matter square is at most
$2n\,160^2$. The positive contraction is bounded by
$2\sum_x\operatorname{tr}(k_x^2)\le2n\,320^2$ on each connection.
The field share has norm below 14. Consequently for
$0\le\lambda\le1/256$ we may take $\|H\|\le800n$.
This conservative bound covers coherent motion and field changes.

Use the first ten positive shifts of the second score. Its value
at zero is exactly zero. The [forward reader](phase.py) sums the
values at $j$ with weights $(-1)^{j+1}\binom{10}{j}/j$.
The derivative error from interpolation is at most
$(2t_x\|H\|)^{11}/11$ by the nodal polynomial at zero and the
nested commutator bound for a payoff of norm one. The emitter
sets the longest tick to $0.008/(1600n)$ and keeps the same
ratios. Add the absolute weight sum times the score error.
The report gives an envelope for the intervals that could be
read, using twice the combined error and numerical allowances.
It derives this envelope from the initial derivative without
claiming a trace of the full sphere dynamics.

The unfiltered envelope uses absolute score error $10^{-20}$.
Direct frequency sampling at that precision would require on
the order of $10^{41}$ repetitions per mean by this bound.
This finite implication is a check on the unfiltered generator.
It leaves a practical measurement of those slopes open.
