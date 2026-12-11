# What one exterior colour counter measures

Observer 1557804672 can infer the initial exchange energy of a ten-observer ring from the frequency with which a blue stock reaches that observer. This works for **every** mixed or coherent preparation with one green stock on source sites 0, 1 or 2, one blue stock at site 5 and red stocks elsewhere. Nine readings on fresh copies determine the complete three-site preparation. The converse fails even when every neighbouring pair of observers knows its complete initial stock distribution in every measurement basis. Two preparations with the same such records give blue probabilities of **1.172% and 4.439%** at the same exterior receiver and exposure. [Counter and work banks](calorimeter.json) · [Calculation](calorimeter.py)

## Preparation and local weighing

Use the first ten addresses in the enrolled target ring of the Level 202 radius-7,904 run, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Sites 0, 1 and 2 have addresses 1557806850, 1557806145 and 1557806147. Site 5 (1557804864) launches blue. Site 4 (1557804672) records a binary blue or other outcome. The closing edge joins site 9 to site 0. [Enrollment](../../row_02/charged_recoil_grating/closed-enrollment.json) · [Collider preparation and local columns](native.py)

Use the native material words 1, 2 and 3 for red, green and blue. Every position carries one load and one charge third. The common compensating exterior and flux preparation match in all arms. The registered full exchange on each bond interchanges the labels with amplitude +1 and preserves its field reading. The simultaneous contact exposure has exchange generator \(H=\sum_{a=0}^9 (I-S_{a,a+1})/2\), in units of one exchange gap. Load differences vanish. Any common electric energy or reference offset drops from the energy difference between the preparations. Exposure \(t\) specifies the commissioned contact action from release to the receiver's terminal comparison. Its conversion to elapsed proper time needs a separate clock calibration.

On independent replicas each pair of neighbours isolates its bond and copies its odd-exchange outcome to a one-gap work register. Adding the ten raised fractions measures the **mean exchange energy of the fully active ring at release**, including both bonds crossing the source boundary. This sum uses separate copies for incompatible neighbouring meters. The work done to prepare stocks, isolate a contact and return the apparatus to its reference lies outside the meter. [Work-register calibration](../../row_02/charged_recoil_grating/README.md#what-the-ten-charged-receivers-read)

Write \(|j\rangle\) for green at site \(j\) with blue at 5. A parity measurement on a sharp green-red pair at 0 and 1 heralds \((|0\rangle\pm|1\rangle)/\sqrt2\) with equal probabilities. A full material exchange of sites 1 and 2 after heralding prepares the separated arms \((|0\rangle\pm|2\rangle)/\sqrt2\). The real phase labels refer to the ungraded Collider exchange. The table reports independent work-bank sums for the specified launches, rounded outward.

| Green launch | Exact sum of ten mean gains | Simulated work-meter interval |
|---|---:|---:|
| Sites 0 and 1, even | 3/2 | 1.4952–1.5042 |
| Sites 0 and 1, odd | 5/2 | 2.4959–2.5049 |
| Sites 0 and 2, even | 2 | 1.9958–2.0048 |
| Sites 0 and 2, odd | 2 | 1.9954–2.0044 |
| Coherent launch \((|0\rangle+|1\rangle+i|2\rangle)/\sqrt3\) | 5/3 | 1.6634–1.6724 |

For the adjacent even launch, the two blue-adjacent bonds each contribute 1/2, and the two bonds crossing the source contribute 1/4 each. The source bond contributes zero. The odd arm changes just that source bond, raising the sum by one gap. For the separated launch, no neighbouring pair contains both sites 0 and 2. Tracing over either of these sites kills the off-diagonal term between the two launch words. Thus **every measurement on any one neighbouring pair**, including its colour coherence, current and work, has the same initial outcome law in the two arms. The prepared field factors also agree.

## Which future readings do the local records fix?

For any three-site preparation, the full initial nearest-neighbour records fix the green populations \(p_0,p_1,p_2\) and the two complex coherences \(a=\rho_{01}\), \(b=\rho_{12}\). They leave \(z=\rho_{02}\) free. When \(p_1>0\), positivity gives the exact disk

\[
 \left| z-\frac{ab}{p_1}\right|
 \leq \sqrt{\left(p_0-\frac{|a|^2}{p_1}\right)
                  \left(p_2-\frac{|b|^2}{p_1}\right)}.
\]

This follows by taking the Schur complement of the middle diagonal entry. Every point of the disk gives a positive density matrix with those local records. When \(p_1=0\), positivity forces \(a=b=0\) and \(|z|\leq\sqrt{p_0p_2}\). Write \(E\) for the future blue effect restricted to the three launch words. Its probability is linear in \(z\), with variable term \(2\operatorname{Re}(\overline E_{02}z)\). The sharp interval therefore has half-width \(2|E_{02}|\) times the disk radius. A zero radius or a zero effect coefficient is necessary and sufficient for all compatible preparations to predict the same reading.

For the separated pair the disk radius is 1/2. At exposure 4 the sharp extrema are **0.01120510 and 0.04490643** (display uncertainty below \(10^{-8}\)); the relative launch phases at the two ends of the disk attain them. The real even and odd arms are fixed by the parity preparation itself. The receiver counted blue on **24,812 and 92,968** of 2,097,152 copies per arm. The even-minus-odd interval is **−0.034489 to −0.030510**. With the exchange coefficient halved on *all* contacts and the action setting held at 4, those two probabilities become 0.3308992 and 0.3336886. With all contact exchange held, blue stays at site 5. This excludes an account of this exterior blue frequency solely in terms of the ring's mean exchange energy or even its full set of initial neighbouring-pair stock readings. The receiver measures material propagation after a release. A prediction for a range, a bearing or clock ticks from a gravitational source requires its own calibrated reading.

## Reconstructing the preparation from one receiver

There are 90 ordered placements of the two distinguished colours. Let \(V\) embed the three launch words in these placements, \(U(t)=\exp(-itH)\), and let \(P\) mark blue at site 4, summed over every green location. Observer 1557804672 repeats the same binary measurement on fresh copies at actions \(2,4,\ldots,18\). Each probability is \(\operatorname{tr}(E_t\rho)\) with \(E_t=V^*U(t)^*P U(t)V\). The nine probabilities are linear in the three populations and the six real and imaginary coherence components listed in the [receipt](calorimeter.json).

The nine-row matrix has **rank nine** for the true exponential. Each placement touches at most four unequal-colour bonds, and \(2H\) is the corresponding graph Laplacian. This gives \(0\leq H\leq4I\). Dropping a scalar phase and expanding around \(H-2I\), the order-152 polynomial for any listed action differs from the exact unitary by at most \(\delta=(2t)^{153}/153!\) in operator norm. The bound follows from the real-axis integral Taylor remainder and unitarity at each intermediate action. Its effect error is at most \(2\delta+\delta^2\). The integer recurrence evaluates the polynomial and each blue effect exactly before rounding to a grid of spacing \(10^{-12}\). Each real matrix entry of the rounded matrix \(B\) is within \(10^{-12}\) of its exact value. Rational inversion gives \(\|B^{-1}\|_\infty<280\). Since \(280\cdot9\cdot10^{-12}<1\), every response matrix inside this enclosure is invertible. This proof includes mixed sources. A reference left untouched by the release contributes through its reduced three-site preparation.

On this launch family the exchange energy is \(2-\operatorname{Re}(\rho_{01}+\rho_{12})\). Contracting the inverse with this linear functional gives the energy weights for the same nine receiver frequencies. Contracting with an unmeasured action's effect instead predicts its blue frequency. For the coherent three-site launch in the table, the receiver inferred **1.6033–1.7391** exchange units and forecast **0.10793–0.11030** at action 5, which was omitted from the inversion. The independent action-5 bank returned **229,346 blue in 2,097,152** copies (0.10795–0.11077). These intervals test the specified prepared copy and frozen reader. Reading both colours, looking up green's position, or intercepting a message from the work meters plays no part in the exterior estimate.

Each bank uses 2,097,152 simulated copies. The receipt includes both outcomes through the trial total, the fixed-point response, the seeds, the nine inferred source-coordinate intervals and the held counts. A weighted sum of independent Bernoulli means with weights \(w\) uses half-width \(\|w\|_2\sqrt{\log(4000)/(2N)}\). Numerical effect rounding contributes at most \(9\cdot10^{-12}\) per frequency since each source coordinate has magnitude at most one. A union bound over the 18 reported intervals gives at least 99.1% simultaneous coverage with ideal instruments. An independent sparse matrix exponential checks every action against the integer enclosures. The deposited counts are fresh finite simulations on the enrolled geometry. [Exact calculation](calorimeter.py) · [Independent checks](test_calorimeter.py)

```sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.colour_exchange_source.calorimeter --verify
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_26/colour_exchange_source/test_calorimeter.py
```
