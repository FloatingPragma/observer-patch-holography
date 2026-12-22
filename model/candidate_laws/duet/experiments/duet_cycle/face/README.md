# Five listeners recover the whole rate profile

**Five homes on one face can reconstruct the twenty clock rates from their own returns.** Each needs four probabilities. Near a uniform profile, fewer listeners cannot give a stable first-order inverse using any finite set of such local returns. This result is for [Duet Cycle](../README.md) at level 0. The final law remains open.

The graph and question rule are known. What the listeners recover is the coefficient at each contact home. They do not thereby recover a three-dimensional volume, a metric duration or the preparation that produced the coefficients.

[Plan](PLAN.md) · [Experiment](execute.py) · [Inverse](recover.py) · [Independent predictions](forecast.py) · [Checks](test_face.py)

## 1 · Substrate

Each of three preparations uses four disjoint cancellation contacts away from 5. Start with one spare half at 5. Each strict repair leaves both endpoints single with one spare each and one signed writing between them. The entering upper hands undo the known contact turns as in the [trail test](../DRAIN.md). Move one spare from each lesser endpoint to a separate initially empty home outside the edges and 5. These moves use ordinary reserve offers including all waits. A pentagon contains at most two of the disjoint written contacts. No face can release. Check settlement, accounts and publication on the complete sphere.

Let $a_i$ be the sum of spare halves and incident squared writings. Each preparation has $\sum a_i=17$. A receiving home can check this count after opening the transfers and signed repairs. The inverse receives none of those reports. Its only inputs beyond the apparatus are twenty local counts.

## 2a · Observer measurements and effective fields

Home $i$ launches in its own positive direction and counts returns to that direction there. Include misses. Put $x_i=p_i^2$ for the square of its upper ready probability. For uncharged signals with no twist, the [return identity](../READINGS.md) gives

$$
Q_{i,n}=\big[T_n(D)_{ii}\big]^2,\qquad
D=I+\sqrt X(P-I)\sqrt X,\quad X=\mathrm{diag}(x_i).
$$

Here $P$ averages the three neighbours. The reader needs $i=0,\ldots,4$ and $n=1,2,4,6$ only. At the allowed integer prices 0, 1, 2 the values of $x_i$ lie inside $[0.894,0.954]$. The following continuous inversion applies throughout that box.

### How to take the square root

The [integer calculation](certify.py) proves the following enclosures for the unsquared return amplitudes.

| Count | Lower | Upper |
| ---: | ---: | ---: |
| 1 | 0.046 | 0.106 |
| 2 | −0.450 | −0.389 |
| 4 | −0.231 | −0.097 |
| 6 | 0.140 | 0.400 |

Conjugating by $\sqrt X$ gives $I+(P-I)X$ with the same diagonal moments. Substitute $x_i=(924+30t_i)/1000$. Apply the Chebyshev recurrence to the emitting basis vector, multiplying each degree-$n$ result by $3000^n$ to keep integer coefficients. Each $|t_i|\le1$. Sum the absolute values of every nonconstant coefficient after collecting equal monomials. Adding and subtracting this sum from the constant coefficient and dividing by $3000^n$ gives the bounds. Thus no reference phase outside the measured system is required for this inversion.

### Four returns at each listener

The first amplitude is $1-x_i$. This determines the five values on the face. The next three sets of homes in order of contact distance from the face are 5–9, 15–19, 10–14. Suppose the earlier sets are known and the next set is at distance $r$.

A closed walk from a listener to that set and back takes at least $2r$ steps. At exactly $2r$ it consists of shortest paths out and back. The lower powers in $T_{2r}$ cannot reach the set. Compute $B_i$ by putting zero on that set in $X$ and taking the return amplitude. In a separate matrix $D_1$ put one there. Farther prices do not enter either calculation. The required linear system is

$$
\mathrm{sign}_{2r}\sqrt{Q_{i,2r}}-B_i=
2^{2r-1}\sum_{j\text{ in set }r}
\left[(D_1^r)_{ij}\right]^2 x_j .
$$

Indeed each outward path through the earlier sets has exactly one final factor $\sqrt{x_j}$, and the return contributes the second one. The sign is in the table. The coefficient $2^{2r-1}$ comes from the leading term of $T_{2r}$.

The first crossing is a matching. The second is the alternating ten-home ring, with each incoming home connected to two consecutive outgoing ones. The third is a matching again. There is a unique shortest path for each reachable pair of listener and new home at these lengths. The coefficients therefore reduce by permutations and positive row and column factors to the identity at distance one and to $I+C$ at distances two and three, where $C$ shifts a five-cycle. An alternating null vector around an odd cycle is zero. Each step is invertible. This recovers the complete profile, hence every local direction and the detector probabilities after any prescribed debit that leaves a known profile. Spendability must be checked separately.

### Why fewer than five listeners lose first-order information

Consider a continuous perturbation at a uniform interior point of the box. Fix any four listeners. Write $A=3P$ and take a nonzero vector $v$ with $Av=v$ vanishing on those listeners. Such a vector exists since the eigenspace has dimension five. The checks use the integer projector numerator $(A-3I)(A^2-5I)A(A+2I)$, whose square is 24 times itself and whose trace is 120.

Each distance matrix $S_r$ has entries one exactly at contact distance $r$. The code verifies that multiplying any $S_r$ by $A$ gives a linear combination of distance matrices up to $r+1$, with a positive next coefficient until the diameter is reached. Starting at $S_0=I$, all are polynomials in $A$. Thus every shell sum $(S_r v)_i$ vanishes at each listener.

Differentiate the diagonal return in the similar representation $I+(P-I)X$ along $\mathrm{diag}(v)$. Each term inserts one $(P-I)\mathrm{diag}(v)$ between polynomials in $A$. The entries of those polynomials depend only on distance by the same recurrence. The diagonal derivative is therefore a weighted sum of the vanishing shell sums. Squaring the amplitude also has zero derivative. For any finite list of stops the readings change by at most second order while the profile changes at first order. This excludes a locally Lipschitz inverse for fewer than five listeners at uniform prices. It leaves discrete prices, other questions and measurements between different homes open.

## 2b · Observer comparison

For finite counts, test the 243 possible assignments of each new set against the measured intervals and retain every surviving continuation. This uses the same formula as the continuous inversion and evaluates both sides in probability units. It knows neither the source distribution nor its total. All three profiles were unique. The subsequent audit of the strict receipts and transfers confirmed all sixty inferred prices.

The readers predict the personal ready fraction for every home at its first incident face. Then 5 sends its independently specified spare to each of the fifteen homes outside the observing face on fresh copies. Each uses it for a paid release. During flight the known spare is absent everywhere. At collection the receiver returns it by ordinary payments. Compare the predicted positive return to the emitter at three counts. A control keeps the five measured prices and spreads the remaining price evenly over the other homes after debit.

| Preparation | Profiles retained | Ready misses of 20 | Paid misses of 45 | Control misses of 45 | Log likelihood gain |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 1 | 0 | 0 | 13 | 401.24 |
| 1 | 1 | 0 | 0 | 8 | 212.37 |
| 2 | 1 | 0 | 0 | 10 | 340.01 |

Use two-sided exact binomial intervals with a union bound at 1% over the 255 survey and confirmation fractions. At a given home only its personal answer on the specified face counts. The comparisons share the same detector rule. The control checks the placement of work beyond the observing face. Reversing all the written signs or supplying equal prices by another route remains invisible to this return measurement. The test does not identify a source species.

## Replay

The survey needs 1,165,885,440 independent detector draws across just three prepared profiles. Each identical neutral launch uses the exact same unaltered prices, zero transfer and deterministic flight. The generator runs the full 100-slot evolution once per home, takes fresh individual detector draws in blocks, records all forty counts and hashes each raw sequence of one-byte outcomes. It stores one representative zero collection to close the unchanged account. No reduced operator or inferred return probability enters sampling. The paid series execute all 69,120 collections and refunds. The [archive](survey.gz) holds the opening contacts and routes, survey counts and digests, face masks and all paid reports. The SHA-256 of its uncompressed bytes is b26e5ed3ffb15c30e48ecaea99f481479eba7cd9df6371c5962ba6588057e688 on both Windows and Linux.

~~~sh
python -B -m model.candidate_laws.duet.experiments.duet_cycle.face.execute 6
python -B -m model.candidate_laws.duet.experiments.duet_cycle.face.certify
python -B -m model.candidate_laws.duet.experiments.duet_cycle.face.forecast
python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/duet/experiments/duet_cycle/face
~~~
