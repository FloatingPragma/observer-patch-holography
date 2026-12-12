# Preparing the alternating cuts from zero field

Observers 2661 and 2663 on the long path, or 10 and 11 on the short path, can prepare the same sequence of mobile electric differences as in the [preloaded experiment](ALTERNATING_SOURCE.md). Start each link at zero. The [replay](native_arm.py) builds every field reading by a strict service and booked exchanges. **The path enclosure reads zero net change.** A unit of negative charge is visible in the current between two positions.

These are replica predictions on the Level 4 enrollment of `20261203-electric-seams-v1`, seed 2026120113. The manifest SHA-256 is `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The [reader](fork.py) checks the released journal, SHA-256 `bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593`. Only the enrollment and the two recorded entrance services come from the archive. We supply the shutters, initial stocks, control operations, comparative clock and release. A shutter isolates material and field on a tree. The [c5 vacuum](../../../SPEC.md) there has zero electric readings and no independent face mode. The same initialization on the entire enrolled sphere would require a separate calculation.

## A current for every cut

Use the [two path lists](alternating_source.py), starting at index zero. Call the first two owners A and B. The initial double is at index $d=1$ on the long path and $d=0$ on the short one. The other entrance owner starts vacant. Once the lower $L$ reaches $k$, the mobile charge **change** in thirds of $e$ at site $i$ is $3\mathbf1_{i=d}-3\mathbf1_{i=k}$. The upper $U$ and vacancy both read zero. Write $b_i$ for the branch totals of the preloaded experiment. To match its path readings we need branch changes

$$
\delta_i=b_i-3\mathbf1_{i=d}.
$$

These sum to zero. Prepare supporting owners as uppers except for the following donors. Use colours 1, 2 and 3 cyclically in donor order. Each colour moves to a recipient in exchange for an upper. Make every delivery by swapping along the unique tree path, then retracing all but the last edge. This transposes the endpoints and restores the intervening stocks. Transient changes to the links count throughout.

* **66 sites.** Extend the branch at 2663 from 2662 to 3737. The 34 donors are these two owners followed by the first owner of each branch at even indices 2 through 64. Their recipients are 2669, the first owners of branches at odd indices 3 through 63, then 330 and 331. The branch at the double gives up two thirds.
* **Nine sites.** Extend the branch at 10 through 57 and 62 to 50. First deliver a lower from 8 to 57 in exchange for an upper. Then deliver colours from 62, 50, 14, 260, 271, 315 and 314 to 56, 268, 306, 267, 264, 312 and 292 in order. The branch at the double loses five thirds. The branch at 11 gains four.

The [tests](test_native_arm.py) start an independent electric reader from zero, replay the writes in both orientations and verify the divergence against local charge changes after every comparison. The field from path owner $j-1$ toward $j$ must equal the sum inside the left cut. Thus

$$
E_j(k)=\sum_{i<j}(\delta_i+3\mathbf1_{i=d}-3\mathbf1_{i=k})
      =\sum_{i<j} b_i -3\mathbf1_{k<j}.
$$

Moving the lower one place right raises the crossed reading by three and lowers its reciprocal by three. Enclosing a single receiving site relative to the preceding position gives $-3$. This is one negative unit by the independent [electric calibration](../../../openwave/row_01/regional_moments.py). An initial charged stock can have zero field change. The absolute charge of every stock cannot be recovered from this field alone.

Let $C_k$ count each retained squared field reading once. Without the deliveries, wait for the same number of comparisons. Then $C_k=9|k-d|$. With the deliveries the results for both mobile backgrounds are

| Path | $C_k$ in order | Change in $C_k/36$ from the preloaded experiment |
| --- | --- | ---: |
| 66 | 238, 235 repeated 33 times | $-13/3$ |
| Nine | 131, 110, 113, 110, 113, 110, 113, 110, 131 | $-1/12$ |

The offsets come from the fixed branches. At equal exchange settings and equal mobile load cost the generators differ by a scalar in their corresponding mobile bases. All line differences and all position probabilities from equal input amplitudes agree. The two loading procedures give **different coherent phases**.

## Keeping both strict alternatives

For the upper background fill all other mobile sites with uppers. The vacancy experiment starts with the other mobile sites vacant, with one exception on the long path. Put an upper at 2660 to keep a second vacancy away from the double. Open the empty store 2661–2682–2685. On the short path open 10–13–5 with an upper at 13 and a vacancy at 5. The entrance is the only retained double–vacancy contact in every preparation.

1. Run the [strict write](../../../electric.py). Each of the two collars has weight $1/2$. Within each, $L,U$ and $U,L$ have amplitudes $-1/\sqrt2$ and $1/\sqrt2$ respectively.
2. Coherently mark whether A holds the lower. Exchange A and B when marked and hold otherwise. Both histories now have $U,L$.
3. For the long vacancy path exchange 2661 and 2682. Then transpose 2660 and 2685 via 2663, 2661 and 2682. For the short vacancy path transpose 10 and 5 via 13. Both store owners now hold uppers. The upper background needs no store.
4. Perform the branch deliveries. Exchange A and B once more if marked and hold otherwise. A holds the lower exactly when marked, clearing the control. Every other stock and every field outside the entrance link agrees across the two histories.

Follow each strict write, swap and hold with one field step. At $h=1/3$ and $\kappa=18$ the c4 phase for one step is $-C/108$. The full swap and coherent control are booked interventions. Hold the release generator during loading.

| Path and background | Active links | Closed chords, exits | Steps | Accumulated $C$, lower at A or B |
| --- | ---: | ---: | ---: | ---: |
| 66, upper | 197 | 30, 111 | 303 | 35816, 35804 |
| 66, vacancy | 199 | 31, 111 | 311 | 35870, 35858 |
| Nine, upper | 32 | 6, 16 | 77 | 5314, 5302 |
| Nine, vacancy | 34 | 7, 16 | 80 | 5341, 5329 |

Only the first and last steps contribute to the difference. On the long path they give $9+3$, on the short path $-9+21$. The amplitude ratio B to A is $-\exp(i/9)$. The controlled exchange against a hold described in the [phase test](ALTERNATING_SOURCE.md) gives minus probability $[1+\cos(1/9)]/2=0.99691675$. Recording the position first gives $1/2$.

For a **sharp launch**, record the entrance assignment instead. Choose A or B in advance. Exchange if needed and otherwise hold, then apply one field step. The entire outgoing stock and field word agrees for either result. The terminal A-to-B readings are $-2,1$ on the long path and $-5,-2$ on the short path for targets A and B respectively. Keep the two collar outcomes and both position results. Ideal feedforward loses no trials.

## A load comparison that separates the backgrounds

Release a sharp lower at A with all mobile exchanges active. Keep the support stocks fixed. The [contact meter](TRANSFER.md) adds $8(n_i-n_j)^2$ on each active mobile link, where $n_i$ counts load. A lower replacing an upper changes charge at fixed load. Every link then has zero cost. A lower replacing a vacancy also transfers one load. Its cost is 8 at either endpoint and 16 in the interior. This changes confinement at identical electric cuts.

For the vacancy experiment let $P$ project onto the two endpoints, $Q=I-P$, and write $V_k=C_k/36$. The released generator is the potential plus $J/2$ times the path Laplacian and the indicated load cost. For $J=1$ or $1/2$,

$$
PHP\le aP,\quad a=8+J/2+\max_{\rm ends}V,\qquad
QHQ\ge bQ,\quad b=16+\min_{\rm inside}V,\qquad
\|QHP\|=J/2.
$$

On both paths $b-a\ge83/12$. The variational principle puts two lines at or below $a$ and all others at or above $b$. Write $R$ for the two-line projector. Then $\|QR\|$ and $\|(I-R)P\|$ are each at most $J/[2(b-a)]$. Indeed on the corresponding subspaces $X=QR$ solves $(QHQ)X-X(RHR)=-QHPR$. For $X=(I-R)P$ the left and right generators are the high restriction of $H$ and $PHP$, with source $(I-R)QHP$. In either case integrate $e^{-tH_{\rm high}}\,\mathrm{source}\,e^{tH_{\rm low}}$ over $t\ge0$. The norm decays at least as fast as $e^{-t(b-a)}$ times the source norm. Split the evolution into the two spectral subspaces. The interior probability at **every delay** is at most $(12/83)^2<0.021$.

For the upper background at $J=1$, subtract one plus the midpoint of the two interior electric readings from $H$. The remaining real matrix $K$ has norm at most $25/24$ by its absolute row sums. The same applies to the vacancy background with load cost switched off. At one neutral exchange unit, the amplitude at B has magnitude at least $1/2-(25/24)^3/6$. This follows from the imaginary part and $|\sin x-x|\le |x|^3/6$. The interior probability exceeds 0.097.

After three exposures of $1/3$ on the [neutral hand](ALTERNATING_SOURCE.md), compare the signed receiving records against the known preparation. At each path site the owners recover the lower indicator from their divergence in thirds by subtracting it from $3\mathbf1_{i=d}$ and dividing by three. Sum the indicators on the interior. This comparison uses each site's mobile divergence, excluding branch stocks.

| Path | Upper or load cost off | Vacancy with load cost |
| --- | ---: | ---: |
| 66 | 0.22224601 | 0.01032478 |
| Nine | 0.22528995 | 0.00835985 |

For 4,096 independent trials and a frequency threshold of 0.059 the one-sided Hoeffding error per decision is below $10^{-5}$. These are power estimates. The comparison distinguishes a transported load from a change of weak projection on the specified meter. It leaves spatial spin, family and the identification of an electron open.

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.native_arm
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_native_arm.py
~~~
