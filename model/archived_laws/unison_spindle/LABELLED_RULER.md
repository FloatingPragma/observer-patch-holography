# A three-dimensional survey that keeps the contact label

**A simple change to the reader matters.** Keep the contact’s
address even when a survey returns a blank. In this reading the
change of central statistical curvature equals the mean relative
entropy of the three contact reports. Erasing the addresses
generally changes that curvature, even with exactly the same
accepted answers. The effect follows from the measured load
changes on all eight Spindle spheres and the calibrated response
law. No change to repair, clocks or storage is required.

**The scope is statistical.** The ruler measures how well a
receiver can distinguish nearby instrument preparations. We have
not established that it measures proper distance between physical
events. The energy calibration is open. The result below tests
one part of the [central Einstein argument](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2903).

[Source measurement](OVERLAP_POWER.md) · [Reader](survey_gate.py) ·
[Single contact](survey_gate.json) · [Labelled contacts](labelled_gate.json)
· [Curvature calculation](label_curvature.py) · [Results](label_curvature.json)
· [Checks](test_overlap.py) · [Lean implications](Fringes.lean)
· [Independent clock test](OVERLAP_CLOCK.md)

## 1 · Which comparisons can be made independently?

Use the **first active write** in the eight [delivered histories](manifest.json).
The two receivers 0 and 79 on L1 or 0 and 319 on L2 compare
the same packets. Either can compute the following readout
after settlement. The clock label fixes the preparation.
There is no assumption of a common elapsed time in the survey.

* **Source.** On one contact measure $D=C-O$, the closing minus
  opening average. Given the comparator settings, $D$ is Gaussian
  with mean $I$ and variance 6. The [independent source reading](OVERLAP_POWER.md)
  uses transfers and two loop reports. The relative entropy of
  the endpoint distributions in nats is $m=I^2/6$.
* **Survey.** Use a separate six-edge loop. Its first and second
  triples give unit quaternions $x,n$ from the actual opening
  contrasts. After removing the known phase, the real loop report
  $Y$ has mean $2n\cdot x$ and the imaginary one $Z$ has mean
  zero. Their errors are independent with variance 3. This is the
  [Loom ruler](../unison_loom/RULER.md) on the unchanged first
  electrical interaction. The real and imaginary detector
  readings never choose the triples.
* **Separation.** Exclude all surveys touching either of the
  source's two force rings or the earlier comparison chain
  determining its transfer. For a three-contact source exclude
  the union. With the source settings fixed this leaves the six
  survey turns free. Require all four [path orders with one common
  last axis](../unison_loom/AXES.md). Their inverse constructions
  support arbitrary nearby choices of $x,n$ in the ideal
  continuous instrument. This is a support result, not a claim
  that every setting occurred. It holds locally at the first
  write without requiring a changed preparation to have the
  same future duration or records.

The layout test admits 2,396 of 2,400 individual contacts and
1,593 of 1,600 three-contact homes. The second count requires
the same survey choices to work for all three contacts at a
home. A receiver may vary the question $n$ for a statistical
comparison. No home has been placed at a point of a spatial chart.

## 2a · A mark with an independently predictable probability

On the hemisphere of the preparation sphere put $y$ equal to
the three vector coordinates of $x$ near $x=(1,0,0,0)$.
Take a unit direction $p$ from the round contact frame and use
$b=p\cdot y$. The identification of that frame with the
quaternion axes and the scale of $b$ are choices. On the
other hemisphere one can repeat the local construction.

Compare the two opposite linear mixtures of electric reports
$(C+O)/2\pm b(C-O)/2$. Each has variance $3(1+b^2)/2$ and
their means differ by $b I$. The Bhattacharyya affinity, the
integral of the geometric mean of the two densities, is

$$
A(b)=\exp\left(-\frac{I^2 b^2}{12(1+b^2)}\right).
$$

The affinity compares two marginal laws. The two mixtures of
a single recorded pair are correlated. No independent copies of
the pair have been assumed.

**Implement the comparison on an actual packet.** Set
$U=\Phi(Z/\sqrt3)$ with the standard normal distribution
function $\Phi$. This is uniform and independent of $Y,D$
under the conditional detector calibration. Give the answer
$Y$ if

$$
U<\tfrac12\sqrt{1+b^2}\exp[-b^2D^2/12]
$$

and a blank otherwise. The threshold is at most $1/\sqrt2$.
Integrating over $D$ gives admission probability $Q=A/2$.
[Lean](Fringes.lean) checks the square completion and derivative
in squared displacement. The [numerical check](test_overlap.py)
integrates both the comparison densities and the admission
probability. This gate is an operation on the records. It has
no role in their generation.

**Three contacts.** In ascending edge order select
$j=\lfloor 3U\rfloor$ starting at zero. The remainder $3U-j$ is
uniform independently of $j$. Use it for the same comparison
on contact $j$. Record $j$ on both possible outcomes. Selection
is part of the reader. All three contact measurements and the
loop report are already in the received history.

The independent trials within each panel use distinct source
edges and distinct survey meters. Match by incidence in address
order before reading the detector outcomes. For the three-contact
reader first take nonadjacent homes greedily in address order.
Condition on the opening contrasts and transactions. Different
trials can share those settings. Source signs and full histories
are never regenerated.

| Reader | Trials | Admitted | Expected | Corrected answer chi-square | Upper tail |
|---|---:|---:|---:|---:|---:|
| Single contact | 720 | 371 | 358.96 | 347.05 | 0.809 |
| Labelled choice | 651 | 342 | 324.45 | 328.81 | 0.686 |

The panels overlap. On the 342 answers, the predicted angular
mean gains 83.80 log units over zero, 4.79 over reversing each
triple and 25.12 over replacing the first quaternion coordinate
by one. The two projections of the selected electrical differences
onto the calibrated first-write prediction and onto the measured
transfer minus loop force are 5.48 and 4.03 standard errors above
zero. The underlying comparisons are conditional on the settings,
with all electric averages and closings held out of both guides.

**Resolution.** For the labelled choices the pass counts themselves
lose 0.096 log units to constant probability one half. Even in
expectation the gain is only 0.020. The corresponding gain in
expectation for the single-contact test is 0.018. These counts
alone cannot establish the dependence of the opening on the source.
The curvature argument instead uses the measured source and the
finite response of the specified reader.

## 2b · What the ruler gives at the centre

Use the [single-question information convention](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1708).
For a differential $dx$ perpendicular to $x$, the maximum
information of an admitted Gaussian answer over $n$ is
$4\|dx\|^2/3$. With $h$ the unit-sphere metric in these coordinates,

$$
h=\mathrm{Id}+\frac{yy^\top}{1-|y|^2},\quad
Q_j=A_j/2,\quad \bar Q=\tfrac13\sum_j Q_j .
$$

All readers below use the same six-edge question. Normalize
information by its central value $2/3$. Using only the information
of the admitted answers gives $g_m=2\bar Q h$. The full
information includes how probable an answer or blank is.

$$
\begin{aligned}
g_{\rm keep}&=g_m+\tfrac32\,\frac13\sum_j
 \frac{dQ_j\otimes dQ_j}{Q_j(1-Q_j)},\\
g_{\rm erase}&=g_m+\tfrac32
 \frac{d\bar Q\otimes d\bar Q}{\bar Q(1-\bar Q)} .
\end{aligned}
$$

Erasing here drops the contact label on every trial. It leaves
every real answer and every admission unchanged. Both full
expressions refer to the output of the specified survey, rather
than all the raw settings and reports used to calculate it.
The coefficient is $3/2$ for this instrument. The paper uses
2 for its differently normalized answer. The two conventions
give the same cancellation in the rank-one case.

At the centre $2Q_j=1$, the first derivative vanishes and the
negative Hessian is $H_j=m_j p_jp_j^\top$. Write
$H=\sum H_j/3$. Let $K(g)=R^{(3)}(g)/2-3$ denote the change
of half the spatial scalar curvature in unit-radius coordinates.
Direct differentiation gives

$$
\begin{aligned}
K(g_m)=K(g_{\rm keep})&=\operatorname{tr}H=\tfrac13\sum_j m_j,\\
K(g_{\rm erase})-K(g_{\rm keep})&=
\tfrac34[(\operatorname{tr}H)^2-\operatorname{tr}(H^2)]\\
&=\tfrac16\sum_{i<j}m_i m_j[1-(p_i\cdot p_j)^2] .
\end{aligned}
$$

To verify it, all three metrics equal the identity and have zero
first derivatives at the centre. Half the scalar curvature is
$\tfrac12\sum_{ij}(\partial_i\partial_j g_{ij}
-\partial_i^2 g_{jj})$ there. The conformal term gives the
trace shown above. An extra term $c(Hy)(Hy)^\top$ contributes
$c[(\operatorname{tr}H)^2-\operatorname{tr}(H^2)]/2$.
For each labelled contact the bracket vanishes separately by
rank one. Combining the labels before calculating information
creates the mixed products. This explains the label dependence
without assuming a gravitational law.

## An exact comparison from actual load records

The three signed impulses sum to the measured change $q$ at a
home by electric balance. Thus $K(g_{\rm keep})\ge q^2/54$.
On every opening find a changed home with no neighbour having
the opposite change. Require joint survey support at that home
and all three neighbours. There are 192 such witnesses across
the eight histories, counted with overlap.

The largest contact there has magnitude at least $1/3$. At its
other end the two integer load changes together have magnitude
at least one. The common contact cancels in their sum. One of
the four others therefore has magnitude at least $1/4$. At one
end two nonparallel directions must contribute. This proves a
strictly positive correction if the label is erased, with no
loop forecast. [Lean](Fringes.lean) checks both load bounds and
the pair expansion. The numerical lower limit for at least one
home in each witness and its neighbours is the minimum squared
sine of the contact angles divided by 31,104. This uses the
supplied round directions.

**Example on L2-9093.** Home 0 changes by −1 on write 1.
Homes 3, 16 and 64 each change by zero. The labelled lower
bound at 0 is $1/54$. Using the two measured opening settings
on each edge and the transfer words, the conditional instrument
predicts contributions 0.0116754, 0.0012768 and 0.1128479 nats
at contacts 1, 4 and 244. Their mean is **0.0419334**.
Erasing the label adds **0.00000485** in the curvature comparison.
These values use the calibrated conditional means. They are not
individual curvature detector readings. A second calculation
takes finite differences of the three metrics on the first
witness and its neighbours in each history. The largest discrepancy
from the formulas over 32 homes is below $1.1\,10^{-9}$.

## What is still needed for physical gravity?

The [small ball relation](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2463)
predicts a statistical area change
$-4\pi\ell^4 K(g_{\rm keep})/15+O(\ell^6)$ at fixed statistical
volume $4\pi\ell^3/3$. The sign and coefficient now have a
source on the recorded repair. Three qualifications are essential.

1. An angular parameter is an instrument setting. Equating the
   resulting metric with proper distances between those events
   still requires a survey independent of this gate. Rescaling
   $b$ locally by a constant rescales the curvature change by
   its square, with no change to the raw histories.
2. The relative entropy is an information comparison. The
   Gaussian displacement preserves ordinary report entropy.
   A first law identifying this comparison with normalized energy
   and a fixed-volume entropy change remains to be shown.
3. Turning the rest contraction into a spacetime equation needs
   a physical clock and compatible cuts through the same event.
   Merely replacing $b$ with $t+p\cdot y$ would supply a null
   direction by construction. There are no ten measured boosts
   here. The [hand test](OVERLAP_CLOCK.md) examines a possible
   clock link independently.
