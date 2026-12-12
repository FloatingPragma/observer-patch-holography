# Preparing two compensated arms at the 10–11 birth

On fresh Level 4 replicas, **10 and 11** can prepare a coherent comparison between two neutral arms and the same arms with one unit of charge transferred. The terminal charge readings agree whether the lower $L$ replaces a vacancy or an upper $U$. The load readings differ. **Only the vacancy experiment transfers a unit of load** between arms.

The [source check](medium_source.py) uses the complete enrollment of `20261203-electric-seams-v1/level4`, seed 2026120113. The run manifest SHA-256 is `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The [release reader](fork.py) authenticates the journal, SHA-256 `bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593`. Both ends of the original contact record a strict service. The input loads are two and zero. The output loads are one and one, the charges at 10 and 11 are $-3$ and zero in thirds of $e$, and the electric change on their common seam is zero. This identifies the $L,U$ assignment on that recorded trial. An original sharp record cannot supply the subsequent coherent comparison. The following detector probabilities use new preparations.

## The supplied aperture and loading rule

The two mobile paths in order from the center are

* A with owners 10, 13, 5, 7, 4, 1032, 1080, 1083, 1082, 1085, 1077 and 1079.
* B with owners 11, 8, 260, 304, 280, 283, 282, 285, 287, 284, 278 and 457.

Keep the first $m$ sites of each. Retain the center seam, both paths, one fixed branch per site and the seam from the last A site to the custody owner. The [branch lists and shutter report](medium_source.py) give all the addresses. Along A use one and two colours alternately, along B two and one. Visit the A branches in site order and then the B branches, filling each outward with the repeating colour word 1, 2, 3. Each colour reads $+1$ third. Each half-filled arm thus has $3m/2$ positive thirds and $m/2$ lowers with $-3$ each.

| $m$ | Custody | Retained links | Closed chords | Closed exits |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 1082 | 40 | 5 | 26 |
| 12 | 1078 | 60 | 8 | 37 |

These are supplied electric and material gates. All retained links occur in the enrollment. Isolating this tree removes all active face circulation. Set each outward flux to minus the total charge downstream, with the opposite reading at the other end. This fixes the entire prepared field. The arm enclosure includes its colour branches. The custody site is empty at preparation and holds only a neutral stock when used. Neither the isolation nor the fillings follow from the journal.

Use a 1 for $L$ and a 0 for the chosen background in the neutral word. The B word is the bitwise complement in the following comparisons. Replace the first two center labels by the original double at 10 and vacancy at 11. Leave the off-center words untouched. Apply the [native repair](../../../electric.py). Each signed collar $(0,2)$ or $(1,2)$ has probability $1/2$. Within each, $U,L$ has positive amplitude and $L,U$ negative, with equal magnitude. Relative to the prepared center flux the two writes at 10 are $+3$ and zero. Keep both assignments coherent.

On the vacancy panel move the upper to custody. Coherently mark whether 10 holds the lower. If so, exchange 10 and 11. Otherwise wait. Now both histories have $U$ at 10 and $L$ at 11. Exchange out along A to custody, then retrace the path except the last seam into custody. This transposes the endpoints and restores the intervening labels. Repeat the initial conditional center exchange or wait. The lower is back on its original end. Its label clears the control. This coherent control and the phases of the full swaps are supplied. A classical record of the control would change the experiment.

On the $L/U$ panel retain the upper in place and withhold each of those swaps. Apply one c4 step with $h=1/3$ after the strict service and after every swap or wait. Hold other material evolution throughout loading. Both panels take $2m+2$ comparisons. The count belongs to this commissioned schedule. For a strict-only comparison use `launches(..., vacancies=False, matched=False)`. That comparison has one step.

## Charged and neutral outputs

The switched word exchanges the two center occupations of the neutral word. Only the center flux differs between outputs. For insertion on A the reading from 10 toward 11 is $-3$ and the reciprocal reading is $+3$. For removal the signs reverse. On separate copies the mobile owners can sum their local loads. At a site, a lower or upper has load one and a vacancy has load zero.

| Inserting $L$ on A | $\Delta N_A$ | $\Delta Q_A/e$ | $\Delta T_{3,A}$ | $\Delta Y_A$ |
| --- | ---: | ---: | ---: | ---: |
| Replace vacancy | 1 | $-1$ | $-1/2$ | $-1/2$ |
| Replace upper | 0 | $-1$ | $-1$ | 0 |

B has the opposite changes. Removal reverses both rows. The last two columns use a common weak frame with $Q/e=T_3+Y$. They are assignments on the [calibrated stocks](../../../SPEC.md), with the upper and lower in one weak doublet. The vacancy experiment has the relative internal weight of an added lower. The upper control changes the weak projection of an existing stock. The readings alone cannot identify spin or a lepton family.

For each alternative let $C$ be the sum of all squared electric readings, once per retained seam per comparison. The electric factor at $\kappa=18$ contributes phase $-C/108$. The table gives $(C_{\rm neutral},C_{\rm switched})$. The words are fixed inputs to the source test.

| A word | Direction on A | Vacancy | Upper |
| --- | --- | ---: | ---: |
| `01011001` | Insertion | 1266, 1284 | 1116, 1278 |
| `10011001` | Removal | 1476, 1494 | 1224, 1386 |
| `010110011001` | Insertion | 2868, 2886 | 2496, 2730 |
| `100101100101` | Removal | 2940, 2958 | 2496, 2730 |

In the vacancy experiment both histories have identical fields between the two conditional center operations. Only the strict and last steps differ, by nine squared thirds each. With the upper retained, the squared difference is nine at every step. Write $\delta=(C_{\rm switched}-C_{\rm neutral})/108$. The amplitude ratio returned by `load` is $-\exp(-i\delta)$, where $\delta=1/6$ for vacancies, $(m+1)/6$ for matched upper controls and $1/12$ for the strict-only upper control. All four initial alternatives, including their collars, are retained. The ideal preparation has no failed herald. The reader rejects incompatible fills, incomplete columns, unregistered contacts or inconsistent electric writes.

## A phase check before release

On test copies wait $n$ more field steps, then compare a controlled central exchange with a hold. The swap interchanges both complete words including the center flux. The last field step is common at each matched output. The minus probability is $[1+\cos(\delta+n/12)]/2$. The settings 0 and 19 recover both quadratures because $\sin(19/12)$ is nonzero. Recording the alternative beforehand gives $1/2$ at both settings.

| Background | No wait | 19 steps |
| --- | ---: | ---: |
| Vacancy, either length | 0.99307162 | 0.41087697 |
| Upper, $m=8$ | 0.53536860 | 0.00084830 |
| Upper, $m=12$ | 0.21938534 | 0.08972032 |

At 4,096 independent preparations per setting on one panel, Hoeffding's inequality gives simultaneous error below 0.028 with probability above 99%. These are sample sizes for a possible acquisition. The [independent calculation](test_medium_source.py) solves the full incidence equation, replays both seam orientations and checks the final detector by two-word matrices. Copies for subsequent dynamics omit this phase detector.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -m "$pkg.medium_source"
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_medium_source.py
~~~
