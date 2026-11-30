# Which neutral products can an eight-sign booking release?

Two simulated stations start with the same upper donor and axial host. Eight comparisons on independent copies set the strength of the next seam operation. Their energy readers keep every booking, including zero, every refused source and both signs of a retained comparison. On the 32-owner guide, spatial fringes and flight records resolve **three lighter neutral products and a fourth at the reference inertia**, classified by booking strength. These are responses of one prepared source at different settings. [Protocol](DESIGN.md) · [Complete observer counts](records.json.gz) · [Finite transport inference](../weak_inertia/WeakInertia.lean)

| Negative signs in eight | Possible words | Central archive bookings | Calculated inertia / reference | Envelope of four measured intervals |
| --- | ---: | ---: | ---: | --- |
| 0 | 1 | 3,274 | Unresolved energy levels | Refusal |
| 1 | 8 | 4,024 | 0.331080 | 0.32708–0.33506 |
| 2 | 28 | 5,284 | 0.527446 | 0.52103–0.53377 |
| 3 | 56 | 6,221 | 0.739178 | 0.73050–0.74788 |
| 4–8 | 163 | 11,197 | 1 | 0.98810–1.01182 |

The archive column uses all 30 internal seams in each of 1,000 sweeps at the central owner of the level-202, 10,003,960-owner Mamenas–Visser cut. The receipt separates all nine counts, every seam and both 500-sweep halves. The published central records have SHA-256 `6410ef579b976b896acb78f245e57b56a9f3ab054d9ba98ba051248376a58b1a`. Those observers posted the contrast settings. The emissions, polarimetry and transport in the other columns are separate simulations on the specified bench. The two stations and opposite windings give four intervals per setting under the inherited simultaneous 99% counting allowance. The saturated words share the same service. [Public central observer records](https://dovybzrnzxfo1.cloudfront.net/runs/20261130-c091c67393-visser-10m-1000sweep/center.records.json) · [Archive catalogue](https://floatingpragma.ai/experiments/lss202-data.html#mamenas-visser)

## Which observer records close the inference?

The source is fixed before its witness copies are compared. At the posted contrast, both local energy tests must admit the upper donor and axial host. For each such pair the native retained comparison produces a cooled donor and an upper collector with probability one half, one quarter for each sign. Separate delivery of the same two stocks gives zero transfer. The complete donor and collector stay in the clear sector. This establishes zero excess on the [calibrated finite current reader](../current_attachment/README.md). From 1,048,576 original launches per station, the three lighter settings produce 184,215 and 184,415 cooled-donor/upper-collector records respectively. The source and energy measurements can refuse even when the booking is positive.

Replicas conditional on the admitted f/e preparation enter the existing instrument from **before** emission. A localized pulse measures the rod. An independent material hand measures the time. The received stock supplies a spatial fringe and the terminal direction after one and two shifts. The two-lag theorem converts those comparisons into finite transport inertia on the guide. The independent standing-phase measurement checks the result. The receipt retains both launch polarizers, all source and guide refusals, and the separate denominators of the source and transport experiments. With the same clock, geometry and direction reader, a zero-turn coin conserves direction at both lags and the precession inverse is singular. [Native instrument and actual stock](../weak_inertia/DESIGN.md) · [Count decoder](verify.py)

The flight simulation samples aggregate binomial and multinomial counts from the native instrument probabilities. Each direction-correlation bank represents two cohorts of $2^{62}$ initial launches. This is a Monte Carlo resource convention for resolving small correlations after many refusals. The archived sphere executed 1,000 sweeps at its central station. These two exposure counts describe different experiments.

## A sharp bound for any comparison-bank size

Let $B$ be the number of comparisons and $k$ the negative count. The public squared contrast is $x=\min(2,4k/B)$. For an internal seam with endpoint vectors $a,b$, the clear-sector rotation axis is proportional to $\sqrt{x}(a+b)/4+x(a\times b)/8$. The vectors $a+b$ and $a\times b$ are orthogonal and both have norm $2\varphi$, with $\varphi=(1+\sqrt5)/2$. The adjacent standing gap and the common-rod, common-clock inertia ratio are therefore

$$
g(x)=\frac{\pi\varphi}{20}\sqrt{x(4+x)},\qquad
R(x)=\frac{\tan g(x)}{\tan g(2)}.
$$

The [native-operator check](census.py) covers both orientations of all 30 internal seams. On $0<x\le2$, the gap lies in $(0,\pi/2)$ and $R$ increases strictly. The least positive value for a bank is at one negative. Directed interval arithmetic gives $R(4/256)>1/19$ and $R(4/257)<1/19$. **257 comparisons are necessary and sufficient to admit a positive line below the earlier guide's 1/19 benchmark on this instrument.** A zero booking has no excited donor gap. OpenWave's published row specifies light neutral products without a numerical ratio.

For the independent orthogonal pure witness stocks, $K$ is binomial with fair signs. Over *all* fixed bank sizes the largest probability of booking such a positive line is **$257/2^{257}$**, about $1.11\times10^{-75}$. Up to 256 the event is empty. From 257 through 511 only one negative qualifies and $B/2^B$ decreases. For $B\ge512$ a qualifying count satisfies $K<B/256$. Markov's inequality on $4^{-K}$ bounds its probability by $4^{B/256}(5/8)^B$. This decreases with $B$ and its value at 512 is below $257/2^{257}$ by exact rational comparison. Source and flight refusals can only reduce the yield. This limit assumes independent orthogonal witnesses, fixed bank size, and one native turn per shift on the internal-seam guide. Other witness overlaps, intercell gateways and operations across several bookings require their own measurement.

The eight-sign protocol exhausts its settings without selecting on lightness. It establishes the finite neutral transfer and curvature comparison on that declared apparatus and excludes reproducing the 1/19 ratio there. The archive supplies no parent-decay and daughter-flight record from the same event. Choosing the prepared f/e source and guide for the physical row has a separate provenance requirement. A discriminating experiment would enroll parent transitions by an independent source clock, retain the donor and measure the charge and two-lag flight of each resulting daughter.

## Replay

The decoder authenticates the stored acquisition, binds each station to its own booking seed and tests the absolute SWAP-minus frequency in each fringe arm. Attenuating both arms can preserve the phase while changing these frequencies. The second command regenerates every station on its declared seed and compares its counts and decoded readings with the published acquisition. Both commands use the checked-in public central extract and run offline.

```sh
python -B -O -m model.candidate_laws.mamenas_visser.openwave.row_09.booking_census.verify
python -B -O -m model.candidate_laws.mamenas_visser.openwave.row_09.booking_census --check
```
