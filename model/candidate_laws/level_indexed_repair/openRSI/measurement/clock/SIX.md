# Can a smaller quantum description preserve the observers' comparison?

**2a and 2b · three pairs of preparations.** On the [same receipts](SEPARATE.md) there are two different tests of a calibration. Can it reproduce the records, identifying mixtures with the same predictions? Can it also treat every binary measurement in the description as available to these observers?

| Requirement | Least Hilbert space dimension | Best chance of identifying which of two balanced preparations was used |
|---|---:|---:|
| Fit the table and respect its mixture equalities | 5 | In dimension five, $1/2+\sqrt3/8$ if all quantum effects are allowed |
| Also preserve the three observed guessing limits under all binary effects | 6 | $5/8$ on every pair |

The difference is about **9.15 percentage points**. The first description can be used with restricted detectors. The second has a common classical record for the whole menu. No assumption here entitles a reader to an arbitrary quantum effect on the repair law.

## What J and the other readers know

Take J at 1028 or 32674306 and the [three V readers](SEPARATE.md#which-receipts-count). On direct Z, pool J's first three signs and each V's first two. Form $(z,m,n)$ as in that experiment, $n=m(-1)^h$. Check the last two signs against the products on matched releases at settings 4 and 7. The three settings are never required on one release. The comparison across books and the [ticket weights](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/device.py) are supplied. Use one placement and one gate order at a time.

Add N of either sign to the four earlier poles. For turned gates the inputs giving the output axes Z, M and N are Z, L and R. Number six cells in the following cyclic order. Each preparation heads the column where its own sign stands alone.

| Cell $i$ | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|---|
| $(z,m,n)$ | $+--$ | $++-$ | $-+-$ | $-++$ | $--+$ | $+-+$ |
| Preparation $i$ | Z+ | N− | M+ | Z− | N+ | M− |

For preparation $i$ the counts are **16 in cell $i$, 8 at each neighbour, zero elsewhere** out of 32. Indices wrap around. The [replay](six.py) also reconstructs the complete frequencies of writer instructions on each of the six preparations with the [same conditional rule](SEPARATE.md#why-no-other-one-trial-comparison-can-beat-58). Thus the six cells suffice for every test whose response given the instruction is independent of the enrollment, including all the archived detector choices. This excludes showing a reader which enrollment was selected. Fresh independent writes under the same unknown enrollment would change the game.

Balance a preparation and its antipode, then give two such axes equal priors. The two cells centred on the chosen axis get $1/4$ each and the rest $1/8$ each. The best guess from the cells wins with probability $5/8$. Even disclosing the whole instruction cannot improve that value.

## Which equalities must a fit respect?

Write $\rho_i$ for positive trace-one matrices, with mixtures represented affinely and one joint measurement for the cells. Give indistinguishable mixtures identical matrices. In particular,
$$
 \rho_0+\rho_2+\rho_4=\rho_1+\rho_3+\rho_5 .
$$
This is the only independent linear relation required. A dependence $b$ among the rows of the table obeys $b_{i-1}+2b_i+b_{i+1}=0$. The adjacent sums alternate and periodicity forces those sums to vanish. The alternating relation holds for the full instruction distributions too. The three balanced pools themselves are distinct.

We can use orthogonal cell projections in a larger space. For effects $E_i$ send a vector $w$ to the direct sum of $\sqrt{E_i}w$. This is an isometry. It preserves the rank of the sum of the six densities and all trace distances. Within each cell keep only the support of its diagonal block of that sum. Positivity makes all discarded rows and columns zero.

A zero count kills the entire corresponding row and column of a positive matrix. Hence $\rho_i$ lives on cells $i-1,i,i+1$. Its corner between $i-1$ and $i+1$ vanishes since only that preparation can contribute to this block in the alternating relation. The block between $i$ and $i+1$ is the same in $\rho_i$ and $\rho_{i+1}$. At cell $i$ its central diagonal block equals the sum of the two neighbour contributions.

## Why dimension five forces a specific prediction

In each cell $i$ pick one unit vector with positive expectation on both neighbour contributions. Each has positive trace, so we need only avoid two proper kernels. Compress to these six vectors. A kernel vector $\lambda$ of the compressed sum is killed by every compressed density separately. Row $i+1$ of preparation $i$ gives
$$
 \overline{x_i}\lambda_i+a_{i+1}\lambda_{i+1}=0,
$$
where $x_i$ is its edge entry and $a_{i+1}>0$ its diagonal entry there. One coefficient determines all the rest. Thus the kernel has dimension at most one and the original support has dimension at least five.

Suppose the fit has dimension five. Each retained cell is one dimensional. Otherwise in a larger cell $i$ replace its vector by a unit vector making $x_i=0$ against the fixed next vector. The new compressed sum must still have a kernel. The displayed equation forces $\lambda_{i+1}=0$ and propagation through the other unchanged vectors leaves only $\lambda_i$. Its diagonal in the sum is positive by the support restriction. This is impossible.

Now every $a_{i+1}=1/4$. Using also row $i$ of preparation $i+1$, a nonzero kernel vector must satisfy $|x_i|=1/4$ and $|\lambda_i|=|\lambda_{i+1}|$ throughout. Choose cell phases making the kernel vector alternate in sign. All edge entries then equal $1/4$. In the cell basis write $v_i=e_i+e_{i+1}$. The forced fit is
$$
 \rho_i=\frac{v_{i-1}v_{i-1}^*+v_iv_i^*}{4}.
$$
Conversely these matrices live on the five-dimensional space perpendicular to the alternating vector, obey the relation and give exactly the required counts. Compress the cell projections to that space to implement the measurement.

Write $\Omega_i=(\rho_i+\rho_{i+3})/2$. For instance
$$
 8(\Omega_0-\Omega_1)
 = v_5v_5^*-v_4v_4^*+v_2v_2^*-v_1v_1^* .
$$
The two differences act on disjoint triples. Each has eigenvalues $0,\pm\sqrt3$ since the two squared lengths are 2 and their overlap is 1. Rotation or exchanging the choices covers every pair. The trace distance is $\sqrt3/4$. With equal priors the [optimal binary test](https://cs.uwaterloo.ca/~watrous/TQI-notes/TQI-notes.03.pdf#page=9) projects onto the positive part of the difference and wins with probability $1/2+\sqrt3/8$. This proposed detector exceeds the limit even for a reader who knows the complete instruction.

## Three tests suffice to force the classical answer

In any dimension require that no binary effect beat $5/8$ on any of the three pairs. For one pair put $D=\Omega_j-\Omega_k$. Then $\operatorname{tr}|D|$ must equal the sum of the absolute differences of the cell probabilities. For each cell projection $P$ we have
$$
 |\operatorname{tr}PD|\le \operatorname{tr}P|D|.
$$
Equality must hold term by term. On a tied cell $\operatorname{tr}P|D|=0$, so $PD=0$ by positivity.

At each cell $i$ choose the two axes centred on its neighbours. They tie here. Their rows must therefore agree. The two neighbour diagonal contributions are equal and each of the two edges vanishes, since each appears in just one of those rows. Doing this at every cell leaves a block diagonal fit. In each cell all preparations have the same conditional density multiplied by the observed probability of the cell, by the central diagonal identity above.

Every further measurement therefore amounts to sampling from the cell. Six orthogonal cells with one dimension apiece suffice and at least six are necessary. This conclusion concerns the specified input menu and reports. The [smaller interface](REFIT.md) leaves two pools indistinguishable and has a different obstruction. Neither result establishes free phase evolution, a Born sampling mechanism or a physical channel for pooling the books.

Run `python3 -IBS six.py` here. This checks the three placements and both gate orders, all six instruction laws, the alternating relation and the spectra by integer matrix identities. The equalities use exact census weights. No finite-noise rank threshold is asserted.
