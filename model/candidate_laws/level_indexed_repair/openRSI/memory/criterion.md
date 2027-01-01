# What makes an independent control sufficient?

[PC-001823](README.md) · [Reference-law implementation](experiment.md)

A fresh launch can erase just the information that matters at the second step. A comparison has to constrain what happens on runs allowed to continue, including the population that reaches the label naturally. Here is one way to make that comparison without intervening at the first return of a scored run.

## Experimental procedure

Use a fixed preparation and lag, or repeat the procedure separately for each one. At launch the visible label must be n. Let X and Y be its indicators for n at the first and second lag. These refer to the uninterrupted trial. The macrorealist hypothesis assigns values to these labels. Include all launch blocks with the weights of the scored population. Within a block allow arbitrary hidden histories and dependence.

Establish launch eligibility and block membership in every arm, including any arm stopped before launch. For a destructive early reading of A, the preparation must guarantee eligibility and identify the block before the stop. If eligibility depends on a later observation, retain A passively until eligibility is established or account for the missing information. Selecting only successful launches in the scored arm can change the population.

1. Use a binary visible detector whose positive report at the second lag means that two component bits differ. Earlier records A and B are available as forecasts of these two bits. Fix the indicator, forecasts, clock and block labels before applying the test. The records may be on different observers' own clocks if the events are matched.
2. Interleave three control arms. Read A alone, B alone or X alone. Each trial may stop at its readout. Collect the three frequencies separately within each launch block. Use a choice made after the relevant record is sealed, or otherwise exclude any effect of that choice on the history up to its readout. Match the preparation distribution. Reading a value may demolish the device after that point. No later outcome from that control trial enters the test.
3. Establish an upper bound δ in each block on the probability that Y differs from the exclusive or of A and B. One route is a finite implication from the apparatus and a measured operating range. The [payment experiment](experiment.md) establishes δ = 0 this way. Another route, when the device keeps its own records without an added tag, is to wait until the terminal records are sealed. On random copies compare only A to the first component, on others only B to the second. The sum of the two mismatch rates bounds δ by the union bound. Include storage and readout errors. These are comparisons **within one history**. No calibration arm needs to reveal the pair of terminal components or the final return. Introducing a logger during a trial requires an independent argument that the same process is being tested.
4. Measure the actual two-lag return r in a separate arm with no midpoint read. Keep it out of the calibration. If a fresh start at the middle date has one-lag return probability q, compare it separately to p to test drift. The estimate of J below does not require q = p.

All these steps concern a system whose histories obey the same sampling protocol up to each stopping point. A setting-dependent source can evade them. If the apparatus is read destructively, choosing a stopping time independently of hidden histories and withholding that choice from the apparatus until the stop is essential. Use a known calibration for reading the pre-existing visible labels. A trial with an absent readout must be charged as unknown or bounded by a separate error analysis.

## Exact bounds from separate frequencies

Within one block let x, a and b denote the probabilities that X, A and B are one. With no restrictions on their coupling, the exact interval for the joint mass of X = Y = 1 is

    L = max(0, x + |a−b| − 1 − δ)
    U = min(x, 1 − |1−a−b| + δ).

**Proof.** The intersection of the two forecast events can range from max(0,a+b−1) to min(a,b). Hence their disagreement probability ranges from |a−b| to 1−|1−a−b|. At the lower endpoint flip up to δ of the disagreement mass to zero to minimize the Y rate. At the higher endpoint flip up to δ of the agreement mass to one to maximize it. Place X first outside Y to minimize their intersection, or first inside Y to maximize it. Both constructions can split any atom by an independent auxiliary draw. They realize the displayed endpoints. Mixing fills the interval. The endpoint claim uses only the total forecast error budget. More detailed calibration data can further restrict it.

A hidden classical machine can implement either endpoint by choosing a permitted row (A,B,X,Y) before the earliest reading and issuing its prescribed readings at the required counts. A hidden counter makes its rule time homogeneous. Thus the calculation includes unbounded omitted memory. Exactness refers to the information supplied to the bound. A particular microscopic law may restrict the rows further.

With block weights w, sum wL and wU separately to obtain J_L and J_U. There is no cancellation assumption between blocks. Let p be the weighted sum of x. For p > 0 the natural return probability is in [J_L/p,J_U/p]. The largest possible positive **joint deficit** is max(0,p²−J_L). A fresh-start comparison gives the signed deficit q − J/p without any assumption about the sign of drift. If p = 0 the return-branch bound is vacuous.

For the **marginal return** r, the same construction minimizes the Y rate in each block before placing X. Thus the sharp floor is r_L = Σ w max(0, |a−b|−δ), independent of x. The largest possible positive marginal deficit is max(0,p²−r_L). Since r_L ≥ J_L, a return through a different label can protect the marginal bound even when the joint term falls short.

**A stronger history check.** Fix one standardized restart with probability q. To require conditional accuracy ε on every observed history class reaching n, use these classes as the blocks. Check L ≥ x(q−ε) and U ≤ x(q+ε) separately whenever x > 0. These inequalities are necessary and sufficient for a guarantee from these controls, by the endpoint constructions. They survive arbitrary reweighting of the blocks, since the conditional probability is a weighted average with weights proportional to wx. If finer histories matter, refine the blocks. The guarantee concerns each retained class averaged over its unobserved details. It does not force equality on every microscopic history.

For independent experimental trials with m control frequencies, confidence at least 1−α follows by enclosing each empirical frequency from N trials in a simultaneous interval of radius √[log(2m/α)/(2N)] by Hoeffding's inequality and a union bound. Add systematic readout allowances before clipping to [0,1]. For L take the lower endpoint of x, the minimum distance between the a and b intervals and the upper δ. For U take the upper x, the minimum distance from 1 to the interval for a+b and the upper δ. Independently known block weights give bounds p_L,p_U as well. A sufficient predeclared tolerance κ is met if p_U²−J_L ≤ κ. Reserve error probability for the scored arm and compare its upper bound on r against p_L²−κ. A disagreement rejects the combined preparation, apparatus and macrorealist hypotheses. It cannot uniquely identify the failed assumption.

## Which other controls could work?

There is a general finite answer at the resolution of a list of assay results. Let Ω contain every allowed table of uninterrupted records, including the visible target pair. Each table can stand for many microscopic histories. Remove a table only by a justified physical constraint. Let v(ω) list the observable control indicators and m their means. Include one indicator for each possible result of a given control, or any equivalent list. A lower bound J ≥ c holds for all hidden mixtures with these data **if and only if** there are real coefficients u and b with

    b + u·v(ω) ≤ X(ω)Y(ω)     for every allowed table,
    b + u·m ≥ c.

Assume feasible data. Sufficiency follows by averaging. Necessity follows from finite linear programming duality for minimizing the mean of XY over nonnegative weights on Ω with sum one and prescribed mean m. The feasible simplex slice is compact, and the feasible optimum and dual are attained. With confidence intervals replace equalities by the corresponding inequalities. This describes identification of the needed return branch, without requiring that a complete hidden variable be measured.

In particular if every occurring pattern of control readings can be completed with Y = 0, any feasible mixture can be replaced by one with J = r = 0 while preserving every control. Fresh-launch tests can be preserved by using a distinct internal flag after a reset. A finite menu of invasive tests can be reproduced by retaining a history of the interventions and branching upon the first intervention, provided shared prefixes agree. Randomization by itself cannot control the continuation on an unvisited branch. A constraint on the uninterrupted future has to come from somewhere. The two precursors supply that constraint in this experiment.

The conclusion concerns the return term at the specified lag and preparation. A stronger assertion about every hidden history can fail even if J = p² exactly. For example a deterministic hidden phase may perfectly predict Y conditional on that phase. Other observables, initial ensembles and lags require their own comparison.
