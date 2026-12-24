# Can two panels predict the same history from different arrival counters?

[Fold](../README.md) · [Local order](ORDER.md) · [Plan](SURVEY_PLAN.md) · [Calibrations](calibration.json) · [Forecast](forecast.json) · [Withheld counts](withheld.json)

**2a · Observer measurements.** Two Fold panels answer different questions about the same preparation. The first knows whether a report arrived by the third addition to each home. The other uses a separate set of sources and asks about the fifth addition. From eight blocks of first-panel counts the reader predicted every second-panel count on both spheres.

**2b · Shared events.** The strongest contrast between receivers has exactly three independent components. Normalizing the response of each family gives the same angles on both panels. Their unnormalized lengths disagree on the larger sphere. These are directions of a selected signal. The experiment leaves physical depth, duration, propagation of matter, gravity and the final law open.

## What was predicted?

The observers are all homes 0 through 19 or 0 through 79. They use the [separate counters](ORDER.md#separate-counters). Group the streams by which homes receive them in the first three additions of the calibration. Each family corresponds to one corner circuit in the recovered surface. This gives 12 or 42 distinguishable questions. Take one stream per family outside the first counter and a different stream outside the second. Resolve ties by the increasing 48-sign name, with minus first. The same family has a known correspondence across panels. The two panels share receivers and compare different bookings.

Each exposure activates one counter and one signal. A home can distinguish the signal as its one report outside the known counter set. Its binary reading is whether this report had arrived by the panel's cutoff. Use separate sharp exposures at every family to obtain the response matrix $D$ with one row per family and one column per receiving home. The entries of $D$ in the [receipt](calibration.json) are bits in home order. The cutoff and family correspondence are supplied calibrations. Both were chosen after looking at the complete record orders.

A fresh Fold sign stream at home 0 selects 128 families by uniform binary rejection. Each booking of the second panel repeats the selection with the same preparation label. The [first reader](panels.py) receives the two calibrations and only eight sums of sixteen binary rows from the first service. It has no family labels for these trials. This is prediction under matched preparations. The second schedule uses separate source signs. Fold's delivery order at fixed active addresses is independent of those signs. The prediction addresses routing, and says nothing about guessing a new random sign.

For each panel use rational arithmetic and set
$$
 B=D^\top(DD^\top)^{-1},\qquad W=YB .
$$
Here $Y$ contains the eight rows of observed counts. The [checks](test_survey.py) require $DB=I$, $WD=Y$, and nonnegative integer rows of $W$ summing to sixteen. Right multiplication by $B$ gives uniqueness. Divide $Y,W$ by sixteen for frequencies. The prediction $W_P D_Q$ was saved before opening the second service. All 160 counts on 20 homes and 640 counts on 80 homes agreed. Decoding the other side gives the same $W$. Every individual sharp calibration was also checked against the original complete launches.

## Which three directions?

The full response has rank 12 or 42. A specific observer question selects a smaller space. Which unit combinations of the family readings have the greatest variance across receiving homes? Let $n$ count homes and $d=D\mathbf 1$. The matrix for this optimization, up to scale, is
$$
 C=n D D^\top-dd^\top .
$$
It is also read from centred paired signs by coding a binary response as twice its bit minus one and multiplying the resulting covariance by $n^2/4$. The top eigenspace maximizes the variance. Keep the **entire** maximizing space and let $E$ be its orthogonal projector. The normalized angular table is
$$
 G_{ij}=E_{ij}/\sqrt{E_{ii}E_{jj}} .
$$

| Homes | Cutoff | Centred rank | Largest eigenvalue of $C/n$ | Next distinct value | Multiplicity of the largest |
|---:|---:|---:|---:|---:|---:|
| 20 | 3 | 11 | 9.472 | 3 | 3 |
| 20 | 5 | 11 | 9.472 | 3 | 3 |
| 80 | 3 | 41 | 15.286 | 11.859 | 3 |
| 80 | 5 | 41 | 132.330 | 30.214 | 3 |

The table displays rounded values. The [exact certificate](spectrum.py) isolates the real roots of the characteristic polynomial with rational endpoints. Let $p$ be its monic square-free part and $a$ the selected root. Evaluate the polynomial $p(X)/(X-a)$ at the matrix $C$. On every other eigenspace it vanishes, and on this one it multiplies by $p'(a)>0$. Thus the result is $p'(a)E$. Synthetic division modulo the irreducible factor of $a$ suffices. The common multiplier drops out of $G$. For each entry the certificate verifies the sign, computes the square in the root field and identifies the real root of its minimal polynomial by interval arithmetic. Both panels give exactly the same table in family order. No tolerance or fitted rotation enters this comparison.

## The finite surface theorem

The [survey](../../../../Lean/ObserverPatchHolography/EinsteinBranch/SurfaceHistoryReconstruction.lean#L78) uses a symmetric table, a three-row comparison $P$ and a span certificate. Every diagonal of $E$ is positive, so $G$ is positive semidefinite of rank three. Each unit row has exactly one antipode. The mean direction is therefore zero. Choose a five-receiver family $r$ in the first calibration and take $c>0$ with $c^2=1/5$. The certificate finds five other five-receiver families with $G_{rb}=-c$. Among these it finds five unordered pairs $b,j$ with $G_{bj}=-c$. This is a check on the measured table. The calculation of $C$ and $G$ never uses $c$.

Use the three differences of the mean, $b$ and $j$ from $r$ as the rows of $P$. They give the [anchor block](../../../../Lean/ObserverPatchHolography/EinsteinBranch/SurfaceHistoryReconstruction.lean#L229)
$$
 M=PGP^\top=
 \begin{pmatrix}1&1+c&1+c\\1+c&2+2c&1+c\\1+c&1+c&2+2c\end{pmatrix}.
$$
The successive pivots are positive by the anchor lemma. Taking $K=GP^\top M^{-1}$ gives $KPG=G$, since these comparisons already span the rank-three Gram factor. This supplies the row identity without choosing spatial coordinates.

Use one positive tick per completed block of sixteen signal trials in each panel. The matched marks are the ordered block ends. With the verified calibration and forecast identities the [finite theorem](../../../../Lean/ObserverPatchHolography/EinsteinBranch/SurfaceHistoryReconstruction.lean#L279) gives a common three-dimensional chart of the normalized signal. In any factorization $G=XX^\top$ both observers place the block mean at $WX/16$. Their differences agree up to the change of axes and chosen tick units. No plane realizes this $G$. This applies the existing theorem to the specified tables. The numerical certificate is Python code. The analogy with motion requires separate evidence.

## What the choices leave open

On 80 homes the ratio of the projected length for a six-receiver family to that for a five-receiver family is strictly between 1.209 and 1.210 at cutoff three, and between 1.048 and 1.049 at cutoff five. The checks compare the diagonal ratios of $E$ by exact inequalities. A single overall scale cannot reconcile those radii. Normalization is essential.

On 20 homes even a weaker threefold eigenvalue gives a different angular table with the same anchor pattern after relabelling. The anchor test alone would not have selected the strongest contrast. The variance criterion and cutoff choices are exploratory. The new data test transfer of readings under these choices. They give no evidence that the observer must use this chart.

One block is a supplied appointment, separate from the [ranked clock hand](../transfer/MODULAR.md). Changing the duration of a pause between blocks would leave every prediction here unchanged. The two readers share the screen and service rule. Agreement is compatible with communication on that surface.

## Replay

~~~sh
python -m model.candidate_laws.fold.survey.replay --workers 4
python -m pytest -q model/candidate_laws/fold/survey
~~~

The [replay](replay.py) repeats every release in reverse service order and checks all digests. The selection stream starts at seed 590050000 or 600050000, at the smallest opaque name. The two sharp series start at 590000000 and 590001000 or their counterparts ten million higher. The two observation series start another 2,000 later. The selection digest covers ordered binary release digests. The forecast digest covers the two sharp series then the first observations. The withheld digest covers only the second observations. The plans, forecast and follow-up were saved locally in sequence and packaged together after the comparison. The commit order gives no independent timestamp of registration.
