# From an observer's hand to an optical clock

**2a · Observer measurements.** On the five-level hand's supplied
reference, the signs give **0.479 modular units per local active
write** on L2. Identifying these units with the modular flow of a
quiet current on an optical interval makes a testable prediction.
If optical labels advance by equal amounts per write, that prediction
fails. An exponential assignment of the labels recovers the same
sign probabilities exactly. A four-event measurement below would
distinguish these assignments independently of detector gains.

**2b · Agreement.** Home 0 and home 79 or 319 recover the same active
records in the [eight settlements](manifest.json). The events here
are writes, resets and signs at identified homes. Durations below
belong to one origin at a time. The result is a calibrated finite
hand clock and a conditional prediction in a 3+1D description.
Whether the records carry the required optical current remains open.

[Calculation](modular_clock.py) · [Per-history events and results](modular_clock.json)
· [Tests](test_modular_clock.py) · [Lean identities](ModularClock.lean)
· [Phase calibration](CLOCK_FIT.md) · [Carriage](CARRIAGE.md)
· [A bound for two echoes on one clock](ECHO_BUDGET.md)

## Which algebra runs this clock?

Use the [executable paper](../../../paper/executable_observer_construction.tex#L594),
**prop:clock**, with the [gauge paper's five-level
reference](../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L613)
\(\sigma=\operatorname{diag}(3,3,3,1,1)/11\). On the full hand
algebra \(M_5\) use the convention
\(\alpha_u(A)=\sigma^{-iu} A\sigma^{iu}\).
Its implementing unitary on the hand, up to a scalar, is
\(\operatorname{diag}(I_3,e^{-iu\log3}I_2)\).
Only operators connecting the two blocks sense this flow.
The [plus sign analyser](QUANTUM_CHECK.md) has such an interference
term. The algebra of the classical journal would give trivial flow.

Every Loom turn and link preserves the two blocks. At a swap, follow
the incoming hand through its own transport. Its modular phase
commutes through these matrices. A crossing changes the load at
both homes and triggers a reset at the end of that write. During
earlier silent writes the hand stayed at its origin. Thus between
the preceding reset at local write i and the next trigger j, the
hand samples \(j-i\) increments **at the origin**, then its sign may
be read elsewhere. The full driven circuit and reset are not one
modular automorphism. The phase calculation removes the known turns
in the analyser. A reset starts a new phase record. No continuously
travelling clock through later writes is inferred.

The [calibrated sign likelihood](clock_fit.py) conditioned on
transactions and opening contrasts is
\(p_+=A+\Re(B e^{-i\log(3)\Delta u})\). Fit a common phase per
write on L1 and freeze it for the L2 comparison. The L1 estimate
is 0.525344 radians or 0.478189 modular units. On L2 alone the
estimate is 0.478983 modular units with 95% outer set
[0.46269, 0.49527], rounded outward. These conversions choose no
additional turns. The reference is faithful and supplied. The reset
preparation is pure. Any other positive odds \(\rho\ne1\) with
\(\Delta u'=(\log(3)\Delta u+2\pi n)/\log\rho\) gives exactly the
same one-step conjugation. The tests check this on all 25 matrix
units. The [Lean modular comparison](../../../Lean/QFT/ModularClockComparison.lean)
requires frequency matching for a continuous intertwiner. A sampled
conjugation does not fix the generator between samples.

## One local history and its conditional 3+1D reading

In L2-6093 the hand from home 0 is read plus at home 48 on write
7. Home 0 resets. Its next hand is read plus at home 64 on write
12. The five-write span on home 0's clock gives
\(\Delta u=2.39094\) using L1. The frozen probability of this second
sign is 0.7120. The [event list](modular_clock.json) gives every
hand from 0 in the 24-write analysis window, including exclusions.

For the additional hypotheses of the [spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2009),
**prop:pair-history-clock** and **prop:inside-sky**, place this observer
at the centre of its own comoving chart. On the expanding half-line
write m for remaining optical delay, y for the three spatial labels
and R for the unknown common length in light-time units. If the two
modular parameters agree, the central path and time prediction are

\[
 y_k=0,\qquad m_k/m_i=\exp[-2\pi(u_k-u_i)],\qquad
 (\tau_k-\tau_i)/R=2\pi(u_k-u_i).
\]

This follows from the current's dilation and
\(ds^2=R^2m^{-2}(-dm^2+|dy|^2)\). In that reading the 7 to 12
interval is 15.0227 in units of R and the remaining delay ratio is
\(2.9902\times10^{-7}\). These are consequences of identifying the
two flows. The sign observes neither a delay nor the physical length R.
Using the hand as an ordinary phase standard at rest in flat space
also fits its signs.

## Can optical labels be affine in the active write number?

Suppose one bounded interval or half-line of the limiting current
covers the entire active history of each home. Allow independent
positive affine optical labels at each home. Absorb their slopes
and offsets into the interval endpoints \(a\le1,\ b\ge T\), where
T is the last local active write. On a bounded interval the current
flow is dilation in \(f(k)=(k-a)/(b-k)\). For \(1<i<j<T\),

\[
 2\pi|\Delta u_\text{current}|
 =\log\frac{j-a}{i-a}+\log\frac{b-i}{b-j}
 \le\log\frac{j-1}{i-1}+\log\frac{T-i}{T-j}.
\]

Each half-line keeps just one term. Moving an endpoint farther away
decreases its term ([Lean](ModularClock.lean), **bound**). This
uses the complete stop even when scoring only the first 24 writes.
For home 0's five-write example the maximum is 0.10159 modular
units and the largest possible probability for the observed plus
is 0.3911, rounded up. One outcome cannot settle the comparison.

Let r be the right side times \(\log(3)/(2\pi)\). For the observed
sign use \(A,B\) above for plus and \(1-A,-B\) for minus. Even
allowing an independent phase in \([-r,r]\) for each outcome, its
probability is at most
\(A+|B|\cos(\max(0,|\arg B|-r))\).
Let U be the product of these maxima and Q the prediction frozen
on L1. Under any admissible conditional sign law P,
\(E_P[Q/U]\le E_P[Q/P]\le1\). The design fixes eligibility and
stopping independently of the sign values. A gain
\(\log(Q/U)>\log20\) excludes that family at 5% for the specified
comparison. Computations use floating point with a \(10^{-7}\) nat
allowance in threshold inversion.

| L2 comparison | Interior signs | Lower bound on gain in nats |
|---|---:|---:|
| All origins | 3,516 | 255.45 |
| Omit the longest settlement | 2,611 | 191.29 |
| No crossing | 84 | −1.28 |
| Home 0 across four histories | 12 | 3.54 |
| Four successive trigger writes | 450 | 8.02 |

Only the pooled comparison is primary. The subsets overlap and are
retrospective. No individual home 0 history clears the cutoff, and
none of its twelve eligible signs was read in place. The stronger
results depend on transport calibration. Multiplying every allowed
phase radius by a common factor still excludes factors through 3.54
on the pooled panel. This does not rule out an unrestricted conversion
or a shorter chosen clock interval. As a control take
\(m_k\propto\exp(-2\pi k\,0.478189\ldots)\) from L1. The predicted
L2 log score agrees with Q to \(10^{-10}\) nat. Assigning this
exponential by construction cannot verify a physical clock.

## Four events give an independent prediction

For each origin and L2 settlement, take its first four consecutive
interior trigger writes if present. There are 150 such sequences.
For instance home 26 in L2-6093 triggers on writes 15 to 18.
Homes 29, 81, 81 and 95 read minus, plus, minus and plus. The
last three signs test three one-write intervals after the initial
trigger. Their combined counterparts across all sequences give the
last row above. Equal *modular* increments remain a calibration of
the common-turn model.

An independent optical instrument could give four labels
\(t_0,\ldots,t_3\) at these same local events. Form

\[
 C=\frac{(t_2-t_0)(t_3-t_1)}{(t_1-t_0)(t_3-t_2)} .
\]

It is invariant under the fractional linear map to the half-line.
Equal nonzero modular increments imply a geometric sequence there,
with ratio \(q=e^{-2\pi\Delta u}\) or its reciprocal. Thus
\(C=q+2+q^{-1}>4\), while affine labels give 4. This strict
inequality holds for any fixed nonzero conversion of the increments.
On matching modular units L1 predicts **22.2267**. Unknown extra
windings or nearly zero conversions change the numerical margin.

There is also a test without individual gain calibration. With the
paper's quiet central current, ordered separated correlations have
the form \(W_{ij}=-g_i g_j/(t_i-t_j)^2\). For positive gains use

\[
 \sqrt{\frac{W_{02}W_{13}}{W_{01}W_{23}}}=\frac1C.
\]

L1 predicts **0.044991** against **0.25** for affine labels. On
the normalized scalar with geometric delays this is also the ratio
of the correlations at lags two and one. See **invariant**, **affine**,
**modular**, **double_ratio** and **lag_ratio** in [Lean](ModularClock.lean).
For nonnegative window functions with disjoint supports, absorb
each integrated gain into \(g_i\). If the sum of the two window
radii is at most a fraction \(\epsilon<1\) of each pair separation,
the measured ratio lies within factors
\(((1-\epsilon)/(1+\epsilon))^2\) and its reciprocal of the point
prediction. This follows by bounding every inverse square on its
support. At 10% the predicted ranges remain disjoint before
statistical error.

The four correlations remain to be identified on the same events.
Neither the sign likelihood nor the [two-band field](QUANTUM_SURFACE.md)
supplies the limiting current, balanced null directions or the
proper-time normalization. The expansion theorem further requires
matched optical charts, common rates or free fall, and a comparison
of actual neighbours' separation. A changing survey radius cannot
substitute for the latter.

~~~sh
python3 -B -m model.candidate_laws.unison_loom.modular_clock
python3 -B -W error -m pytest -p no:cacheprovider -q model/candidate_laws/unison_loom/test_modular_clock.py
cd Lean
lake env lean ../model/candidate_laws/unison_loom/ModularClock.lean
~~~
