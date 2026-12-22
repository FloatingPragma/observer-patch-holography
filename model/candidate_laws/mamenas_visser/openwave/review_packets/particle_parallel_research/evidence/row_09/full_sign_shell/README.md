# A measured phase-shell premise on the actual receiving code

**IT'S NEVER ABOUT THE STATE, IT'S ALWAYS ABOUT WHAT OBSERVERS MEASURE, COMPARE AND RECORD.**

The actual retained receiver of source contact (0,1) fails the finite real-frequency temporal recurrence on the specified native receiving cycles. This result sums **both public signs**. It neither conditions on a positive history nor treats a negative history as a missing launch. Complete final binary X/Y detectors count every original start. The native result is attenuation, while a separately supplied exchange control gives an undamped cosine. [Observer laws, all counts and interval gates](results.json) · [Exact source, geometry and instruments](DESIGN.md)

The source is the same calibrated sector0 g/e preparation as the [clock-energy transfer](../native_energy_transfer/README.md) and [receiving quantum-reference experiment](../phase_transport/README.md). Its idle reference distinguishes the initial vacuum and excited arms. After source0 is parked, a native launch contact averages receiver1 with its neighbor. Fixed matching cycles then service only the receiving array. The four-port receiving cycle is (1,5,4,9); the ten-port receiving cycle is (1,5,4,2,3,6,10,7,8,9). These are the lexicographically first smallest and largest even cycles containing receiver1 and excluding donor0 on the actual cell. Other services are idle.

For N receiving sites and dimer winding q=2πw/(N/2), let Gamma=1/(2sqrt(N)) and lambda=(1+cos q)/2. The actual joint receiving/reference signed contrast is

\[
 C_n=\Gamma\lambda^n,\qquad Y_n=0.
\]

For a nonzero winding, the measured previous/center/next readings cannot obey C0+C2=2cos(theta)C1 at any real theta. Every such recurrence requires |C0+C2|≤2|C1|. The native exact gap is Gamma(1−lambda)^2>0, and the two independent simulated laboratories resolve a positive lower bound. Across all nonzero windings in both laboratories, the smallest 99% lower bound on |C0+C2|−2|C1| is 0.0116846. The native zero-winding control is stationary. A dark center is retained without assigning it a frequency. [Finite recurrence and branch identities](FullSign.lean)

On the ten-port cycle, lambda is 0.654508497187 for winding1 and 0.095491502813 for winding2. These give exact recurrence gaps about 0.0188732 and 0.1293586 in the original signed-contrast units. A positive mean source frequency alone would not have tested this premise.

## Why summing the full signs gives this result

The receiving vacuum is G=g⊗…⊗g. On an AB-plus result, every possible pair of self signs clips the contrast to zero. The positive branch therefore acts on the coherence ket by the sharp SWAP projector S+=(I+F)/2. On an AB-minus result, either permitted contrast gives a common endpoint turn following S−. Both Bminus G=0 and Bminus†G=0: the turn maps a product with identical endpoint rays to another symmetric product. Sector projectors preserve the selected triplet. These identities hold on every oriented native edge, independent of ancillary self-sign probabilities.

A history containing any negative result contributes zero to the vacuum/reference cross term. Its population is retained and gives equal probabilities for the two final binary signs. Later native service cannot reconstruct the lost R0/R1 cross term from that branch. Summing every history therefore reduces only the **signed coherence marginal** to the product of S+ operators. It does not replace the complete process by postselection. The full six-level branch/vacuum identities and Kraus completeness are audited on all 60 oriented seams in both sectors.

One launch contact produces a symmetric initial dimer coherence. Between-dimer then within-dimer service gives a′j=(a(j−1)+2aj+a(j+1))/4. This has eigenvalue lambda on a Fourier dimer mode. The emission contact halves the source/reference coherence; the launch halves each of its two location amplitudes. Their overlap with the normalized final mode fixes Gamma independently of the later recurrence data.

The final effects are (I±X)/2 or (I±Y)/2 on the receiving array and retained reference. They are complete positive effects on the entire Hilbert space. The analyzer's orthogonal complement contributes a fair binary outcome. The receipt stores these exactly marginalized final laws and seeded binary draws; it does not represent an acquisition of every internal public tape. The operator implication covers all those histories.

The complex-visibility comparison control gives a nonzero receiving Y signal. The deterministic exchange control produces the zero-initial-phase cosine Cn=Gamma cos(nq), so the independently checked cosine polynomial C0*C2−2*C1²+C0² vanishes. These controls use the same source, sites, launch and final detector. They identify sensitivity to a genuine phase and distinguish native attenuation from a supplied unitary propagation operation.

## Consequence for the light-mass route

[OPH.ClockedMatterWave.recurrence_to_cosines](../../../../../../Lean/Screen/OPHScreen/ClockedMatterWaveRecords.lean) consumes this real temporal recurrence together with its spatial and native-stencil premises. The temporal premise is rejected on this emitted code and controller, so that theorem cannot establish a light mass here. The mathematical result concerns these local clock records. It excludes neither light excitations on other native collective sources nor a different measured clock or controller. No physical rest mass is assigned by attenuation or zero-winding stationarity.

Run from the RER root:

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_09.full_sign_shell --check
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_09/full_sign_shell
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_09/full_sign_shell/FullSign.lean)
```

The finite computed probabilities carry the claim. The counts are simulated draws, not physical laboratory acquisition. Full OW-09 submission clearance is absent.
