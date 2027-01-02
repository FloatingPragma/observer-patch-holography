# A frequency at 23 that 19 and 40 can test

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** If a stationary reference line at 23 covers the detector's occupied energy range, **19 must receive more than $137/12+10^{-4}$ cycles between receipts 5 and 10**. A separate local field measurement can then supply a lower bound on the gravitating source, even if parts of the source run faster than 23 and others slower. The reference line and field measurement are proposed tests.

[The 28 trials](COMMON_WINDOW.md#one-question-in-every-preparation) · [Action bounds](INTERVAL_ACTION.md) · [Source and geometry](../../../experiments/tidal_shape/registration/sky/MASS.md#what-the-gravity-implication-needs) · [Exact checks](source_line.py)

## Count cycles before either release

Use command one, zero shift and route, thresholds 113 and 118. After first clearance give 21 and 38 equal amounts of 40 or 60. Include the original purchase, each of the five later one-unit cuts at 40 and the separate simultaneous one-unit variation at 10, in both priorities. At every completed local update in the indicated window, 23 reads its last two signed entries and the parity of its receipts from 40. Count from the purchase. Use the [same autonomous instrument conditions](INTERVAL_ACTION.md#the-action-paid-by-the-detector), including all control, timing, memory and power. Take certain answers at reproducible dates on independently stopped copies.

In the microscopic description let $B$ be the finite width of an energy interval containing the **entire occupied spectrum** of this generator, in units conjugate to 23's proper time. Put $h_{\rm P}=2\pi\hbar$. Independently certify $B\le h_{\rm P}\nu$ for a reference frequency $\nu$ at 23. For example, independently bound both spectral edges of the prepared apparatus and use a calibrated oscillator covering their difference. A visible transition alone supplies no upper edge. Keep the oscillator isolated from the apparatus or account for it in the generator.

In the stationary spacetime description match the line emitted at 23 and received at station $i$. Let $V_i$ be that station's own duration between the listed receipts. Require the corresponding stationary slices to enclose the operation at 23, with the matched payments in causal order. Normalize the static lapse to one at $i$. Then the duration $T$ at 23 satisfies $T\le N_{23}V_i$. Compare phase on a steady path with fixed propagation and handling delay. Require the line present throughout the reception interval, with frequency $\nu_i=N_{23}\nu$. The finite train emitted during the operation alone need not arrive inside that interval. The station uses its own proper time and local phase readings. Neither a shared time origin nor a numerical conversion of 23’s clock enters the prediction.

| Station | Receipts | Ends at 23 | Received cycles $n_i=\nu_i V_i$ must exceed |
|---|---|---|---:|
| 19 | 5 to 10 | 25 to 38 | $137/12+10^{-4}$ |
| 19 | 5 to 11 | 25 to 43 | $1321/84+10^{-4}$ |
| 40 | 4 to 9 | 17 to 36 | $989/60+10^{-4}$ |
| 40 | 4 to 10 | 17 to 40 | $577/30+10^{-4}$ |

Count phase in turns including both fractional endpoints. Bound drift, changes of path, phase slips and measurement errors. An upper bound at or below a threshold rules out the joint calibration. No comparison with a release reading enters this test.

**Proof.** Write $D$ for the threshold in a row. Restrict the generator to its occupied spectral subspace and subtract the lower edge. Call the resulting operator $H$, with $0\le H\le B I$ and mean $E$. The [interval theorem](INTERVAL_ACTION.md#the-action-paid-by-the-detector) gives $ET>D\pi\hbar$. Apply it again with $B I-H$ starting at the final preparation. This auxiliary unitary visits the same samples in reverse order up to a common phase at each date. The distinct blocks, three-answer comparisons and adjacent gaps used in the proof survive reversal. No observer undoes a record. Hence $(B-E)T>D\pi\hbar$. Adding gives

```math
 n_i\ge\nu T\ge BT/h_{\rm P}>D .
```

## A local inventory in units of the same line

The two descriptions must now agree on a second measurement. Identify a stationary part $P$ of the same source inside the smaller sphere. At its supported local observers measure the frequency $\nu_x$ of the same reference line and a nonnegative lower bound $w(x)$ on the **total density** $\rho(x)$ entering the radial energy balance. Use proper volumes, include supports and control any backreaction from the pilot and measuring apparatus. Establish the density identification independently of the release readings. With a static path $N_x\nu_x=N_{23}\nu=\nu_i$. Form

```math
 q=\int_P\frac{w(x)}{h_{\rm P}\nu_x}\,dV .
```

This dimensionless number needs no choice of which supporting clock runs fastest. Under the [interior balances and static vacuum band](../../../experiments/tidal_shape/registration/sky/MASS.md#what-the-gravity-implication-needs), including nonnegative total density and $\rho+p_r\ge0$, the exterior mass parameter $M$ in length units satisfies

```math
 \frac{M}{G F_i}\ge\int N_x\rho\,dV
 \ge h_{\rm P}\nu_i q,\qquad
 \frac{M V_i}{G F_i\pi\hbar}\ge 2q n_i .
```

For $q>0$ the last expression exceeds $2qD$. Thus **$q\ge1/2$ suffices for the numerical mass floor** in [the two-release prediction](INTERVAL_ACTION.md#from-a-local-reading-to-a-source-bound). If $0<q<1/2$ retain the smaller factor $2q$, or use the measured cycles directly. For example $q=1/8$ guarantees only a quarter of that floor from the threshold alone. Use conservative bounds for the measurements. If several rows apply to one preparation, convert the 40 bounds using [the surveyed gain](TWO_FALLS.md#the-prediction) and take the largest valid bound. Never add overlapping inventories or windows.

**Changing the line is a control.** On the same source with unchanged density estimate, quadrupling every pilot frequency multiplies $n_i$ by four and divides $q$ by four. The product $q n_i$ stays fixed. In particular the measured mass estimate from $2q n_i$ already follows from the inventory and static transfer alone. The microscopic prediction adds the independent lower threshold on $n_i$, which can be tested with that phase count withheld.

**One possible field comparison.** In the [Maxwell convention](../../../experiments/tidal_shape/registration/sky/NORMAL.md#one-signed-measurement-on-part-of-the-path), take a signed component $e(x)$ of the total local electric field along surveyed axes. If the remainder of the total density is nonnegative after accounting for all interactions, $w=e^2/2$ is sufficient. Two spatial integrals suffice by Cauchy–Schwarz,

```math
 q\ge\frac{\left|\int_P e\,dV\right|^2}{2h_{\rm P}\int_P \nu_x\,dV}.
```

For a check in units $h_{\rm P}=1$, use two cells of proper volume $1/3$ each. Frequencies $1,2$ and components $1,2$ give $q=1/2$ and equality, even with the emitter frequency $3/2$ between the two. Halving both components gives $q=1/8$. Opposite components $2,-2$ in separate cells give $q=1$ but the signed integral vanishes. Conversely, opposite equal fields superposed in one cell cancel before squaring. Summing their separately measured intensities can create a false lower bound. These are algebraic controls, with no claim of a static solution realizing the cells.

## What the measurement would establish

A source floor alone does not identify which part powers the detector. Even an unrelated stationary contribution inside the same sphere could give that floor. To cover the detector's actual mean above the occupied lower edge by this inventory, it suffices to certify $h_{\rm P}\nu q\ge E$ on the active region throughout the operation. In particular $q\ge1$ suffices with the width test. Attribution to a controller or battery also needs evidence of its role and the absence of an omitted drive.

**Control for hidden energy.** For a row with $p$ stops, use equal gaps of one and $h_{\rm P}=1$. In a Fourier clock with equal weights on energies $j/p$ for $0\le j<p$, the $p$ samples are orthogonal. A fixed detector can assign each sample its recorded label. Add one to each nonzero energy. All sampled phases and answers stay unchanged. The new width is $2-1/p$ and the mean is $3(p-1)/(2p)$, above half the width. At $\nu=B/h_{\rm P}$ an inventory with $q=1/2$ therefore need not cover this mean.

In particular a common clock index can coexist with [constant field energy](../../../../../../Lean/Geometry/CommonWorldMaxwellClockJoin.lean#L480). The [first-law identity](../../../../../../Lean/Thermodynamics/FirstLawIdentity.lean#L39-L47) requires independent identification of the physical generator. The [small-ball result](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SmallBall.lean#L94-L121) takes the stress identification as a premise. Neither supplies the density reading here. The archives establish the answers and payment enclosures. The generator, line, stationary placements, local stress, geometry, coupling and undisturbed releases remain physical tests.

Run `python3 -IBS source_line.py`. The reader checks the 28 trials in both mathematical orientations, the four thresholds, the hidden turns and the field controls using exact arithmetic.
