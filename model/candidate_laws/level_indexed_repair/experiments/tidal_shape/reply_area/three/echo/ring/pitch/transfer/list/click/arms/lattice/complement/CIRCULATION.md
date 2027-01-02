# Three signed counts predict the fourth

**2a · Bounded Level 202, seed 1486.** Six workers count payments around their ring. Three tests predict the fourth signed count on all 80 openings. Squaring the count gives a reversible sequence with positive correlations at every available lag when all four starting positions have equal weight. A comparison of adjacent changes still rules out a positive self-adjoint transfer at this spacing.

[Exact check](circulation.py) · [Original bills](stops.json.gz) · [Later bills and controls](after_grant.json.gz) · [Sponsor books at 59](shift59.json.gz) and [83](shift83.json.gz)

## The four readings

At 8 take a separate [stopped copy](DISCHARGE.md) at the close of the intake containing receipt 24, 25, 26 or 27 from 19. Check that 23 has the same count from 40. Hold the sponsors and finish outstanding payments. On each copy give one unit each to 8 and 23 and record every payment until the workers finish again. This second bill alone gives the reading.

Use the cyclic order 8, 21, 38, 23, 10, 3. Each worker counts payments to the next worker as +1, to the previous as −1 and outside as zero. Add their six counts to obtain $J$. Each directed payment contributes once. For the opening with no extra units the first three counts are $2,-1,-1$. Their sum is zero, so the prediction for the fourth is zero.

Between consecutive cuts the two sponsors supply exactly the two test units. By [order independence](DISCHARGE.md#why-the-two-stages-matter), each test therefore takes the workers to the next cut's completed last directions. The checker first enumerates the [320 allowed lists](FOREST.md#why-there-are-exactly-320-possibilities). Four tests restore each list. Over those tests workers 8 and 23 pay twice through each door, the others once. Hence

$$
J_{27}=-(J_{24}+J_{25}+J_{26}).
$$

The reader predicts all 18 fourth door counts by subtraction before reading that bill. Both paces and receipt priorities agree. This is a retrospective check on related copies, with one reading per sponsor payment and no assumption about elapsed time.

## Changing the preparation

At [later cuts](AFTER_GRANT.md) one unit at 23 restores the original response. Keep the prediction from the first three original bills. Omit that restoring unit on the later copy and **78 of 80** fourth squares change. The example now ends at $-4$, with square 16. Across all four positions, 291 of 320 signed counts and 276 squares change. The earlier comparison counted changes to any of the 18 entries of a bill, giving 316 of 320. These tests retain different information.

A correlation also changes. Give the 80 openings equal weight and keep the first cut fixed. Use the first three signed counts to predict the covariance of the first and fourth **squares** across openings. Substituting $(J_{24}+J_{25}+J_{26})^2$ for the withheld square gives $8311/1280$, exactly the measured covariance. Keep the original first square and use the later fourth without restoration. The covariance falls to $6797/6400$.

## The reflection test

Set $Q=J^2$. Its sums over the 80 openings at fixed cuts are 261, 165, 265 and 185. To test stationarity give the four cyclic origins equal weight, justified as a possible sampling protocol by the four-step return. Rotation invariance then holds by construction. The 320 words have 59 distinct values and their frequencies agree under reversal. The later control has exactly the same distribution of four-reading words after averaging origins. Matching openings and cuts is essential to see the change.

The mean is $219/80$. For centered correlations $C_k$ the counts give

$$
6400(C_0,C_1,C_2,C_3)=(122679,7519,16039,7519).
$$

For a positive self-adjoint transfer $T$ with $C_k=\langle v,T^k v\rangle$, the reflected product of adjacent differences must be $\langle (I-T)v,T(I-T)v\rangle\ge0$. Instead, using indices 0 through 3 from the chosen origin,

$$
E[(Q_1-Q_0)(Q_2-Q_3)]=C_1-2C_2+C_3=-213/80.
$$

Even the adjacent counts for readings 0 and 9 give the matrix $\left(\begin{smallmatrix}36&8\\8&0\end{smallmatrix}\right)$ with negative determinant. This excludes a stationary reversible diffusion with instantaneous readings at equal intervals on these exact frequencies. A constant plus two discrete harmonics fits exactly. The weights of $1,\cos(\pi k/2),(-1)^k$ are $38439/6400,1333/160,773/160$. They describe a repeating response to supplied units. The copies establish neither propagation nor an excitation energy.

Run `python3 -IBS circulation.py` here. With simulator dependencies, `python3 -IB stop.py` and `python3 -IB after_grant.py` repeat both traversals and check the two bill archives.
