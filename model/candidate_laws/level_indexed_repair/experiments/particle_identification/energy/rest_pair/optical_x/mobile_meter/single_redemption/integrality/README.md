# Can two isolated purchases each read half a signed unit?

**No, on this calibrated detector.** On independently operated copies, each complete, once-redeemed reading is an integer in the common T unit. This holds for every finite initial worker stock, including vacancies, every initial set of ready doors, and any finite set of ordinary admissions. The two readings may use different initial stocks and hands. If a separation also conserves a total reading of one unit, its two individual readings therefore cannot be ½ and ½. The theorem makes no restriction to the three optical catches already measured. [Independent outlet measurements](../README.md) · [Finite verifier](read.py)

### What the two observers measure

At each of nine exterior receivers keep the cumulative number of payments from the working circuit; its named pilot supplies local closing marks. Compare a loaded history against a specified reference history at the corresponding marks. Count every science payment from the opening of the comparison, including initial clearance, vacancy filling, warmup and the two switch grants. On both arms keep the exterior closed and provide the same subsequent T/Z drive. Score the continuous 2,466-slot survey, taking the calibrated signed sum of the nine mean differences. A complete reading on a single prepared pair has a definite value. A statistical mixture of different preparations can have a fractional mean.

Let the exterior gains be g, and let h(u) be the mean value of the three neighbours of worker u, with g on the exterior. Define the local hand value with its zero at door 0 by

$$
\phi_u(k)=\sum_{j=0}^{k-1}[h(u)-h(\operatorname{payee}(u,j))].
$$

Three such increments sum to zero. A payment conserves the sum of worker stocks weighted by h, the hand values and the signed accumulated exterior receipts. For an initial stock s, initial hand k and additional science admissions J, the predicted whole-course reading relative to any second such preparation is the difference of their two accounts

$$
Q(s,k,J)=\sum_u h(u)[s(u)+J(u)]+\sum_u\phi_u(k_u).
$$

The common calibration funding cancels. In both arms, every scored cut has one resident at each worker. Each arm visits every recurrent hand setting once, so its mean final hand value also cancels. Earlier changes to local doors are included through the initial or final account at the corresponding cut. Pre-existing exterior tally differences may either be subtracted at the specified origin or included at their known weights. Unaccounted external work, an incomplete survey or a detector taking a different weighted average changes the comparison.

### How the lattice is forced

Four calibrated source columns on the original 822-grant exposures determine the installed outlet-group weights (+3,+3,−3,−4); the unselected exterior contacts carry zero. In the worker order C, N, T, M, Z, P, W, Y the harmonic readings are **(0,0,1,−2,1,−1,0,−3)**. The finite reader checks all eight by the named contact equations and the recurrent payments, and checks the six independently purchased columns available for C, N, T, Z, P and Y. Thus every stock coefficient and every hand increment in Q is an integer. [Contact survey](../schedule.py) · [Calibration columns](../../books.json.gz)

A stronger implication uses only the integrality of the nine individual outlets and selected interior standards. They may otherwise have different gains. T neighbours C and two exterior contacts, M neighbours C and two exterior contacts, and C neighbours M, Z and T. If h(T) is integral, these three equations give h(C), 3h(M) and 3h(Z) integral. The Z equation then gives h(N) integral. The W equation gives 3h(W) integral. N neighbours P, W and Z and therefore gives 3h(P) integral. The P equation now gives h(Y) integral, and Y's equation in turn gives h(P) integral. Every account is then a multiple of one third. Even this larger calibration class excludes a half, and both optical stations P and Y individually have integral gain. An additional integer reading at Z forces M and W integral through C and N. This completes the whole-unit proof with just two interior standards. [Lean theorem over arbitrary real worker values and integer exterior weights](WholeMeter.lean)

The distinction between the two statements is sharp. There are integer outlet weights that keep T = +1 and C = N = 0, and give Z = ⅓, M = −4/3 and W = ⅔. Conversely, permitting one fractional exterior gain and independent weighting of the nine outlets allows **all four original source readings** T = Z = +1 and C = N = 0 with P = Y = +½. In ascending outlet ID order the weights for the latter control are (−2, 1, −5/2, 3, −3, −3, 0, 1, 2). Applying them to the existing 822-grant columns produces the halves exactly. It changes the meter: in particular observer 32676864, previously unweighted, would require gain −5/2. The [vacancy and paid-turn controls](MEASUREMENT.md) give both half readings under this changed weighting. Those exposures use separately enrolled products. The installed work meter's common electric coupling and its coverage of all physically isolatable electric products remain open.

### Why an empty pocket fits the same proof

Finite admissions clear. Otherwise a worker that issued infinitely often would use each of its three doors infinitely often, forcing infinitely many payments along a path to a closed exterior outlet from finite stock. Legal stabilization commutes with finite additions: relative to a completed sequence, before any first excess issue at a worker, all its incoming payers have used at most their prefixes in that completed sequence. The worker cannot have more than the completed worker's stable holding, at most one. Once a worker obtains a resident it keeps at least one under ordinary clearing.

After a worker has received or been admitted m units, it has issued at least m−1 by clearance, irrespective of initial stock. Any particular door has carried at least the floor of its issue count divided by three. Along a worker path of length d, therefore, F(0) = 1 and F(d+1) = 3F(d)+1 grants at its source suffice to fill the far pocket. The farthest worker from T is Y, five steps away. Thus 364 admissions fill every pocket and 49 further T admissions reach recurrence.

The **sharp universal warmup is 230 T admissions**. Starting with all eight pockets vacant, the checker runs all 6,561 initial hand vectors. Some take 184 grants to fill; four take 230 to reach the recurrent resident set. For example (2,1,1,0,0,1,1,0) needs 230. Any extra initial stock can equivalently be admitted after those 230 grants by abelian stabilization. Such additions preserve the full resident recurrent set, as checked for every single source in the [survey certificate](../schedule.py). The same bound holds for any finite initial stocks and admissions whose integer counts and paid records can be stored. In the [vacancy acquisition](MEASUREMENT.md), the observers read −1 for P with a Y vacancy and also with every worker initially empty, −3 for Y with P and Y vacant, and +2 for a paid P-to-Y turn when its surplus was recovered. Other initial stocks are covered by the finite implication. [Which boundary choices the standards distinguish](CALIBRATION.md)

Run `python3 -IBS read.py`. To check the algebraic theorem, run `lake env lean` from the repository’s Lean directory with the absolute path to `WholeMeter.lean`.
