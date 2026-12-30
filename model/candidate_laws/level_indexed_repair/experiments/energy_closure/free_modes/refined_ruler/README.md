# What survives a finer spatial ruler?

**Halving the bin spacing changes a dimensionless frequency ratio from 1.848 to 1.962 in the scalar hopping chamber. A known massive wave gives 1.820 at both resolutions.** The walls, physical wavelengths and dwell standard stay fixed. Ada and Bea use three measured frequencies. Neither a fitted frequency zero nor a choice of seconds can change their result. [Registered test](PLAN.md) · [Paid observer books](books.json.gz) · [Collider replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=refined-matter-wave-ruler)

### 2a · A held comparison from three spatial gratings

Use 256, 768 and 1280 half-waves between the walls. Call their measured frequencies ω₁, ω₃ and ω₅. The observable is R = (ω₅−ω₃)/(ω₃−ω₁). Take the original values from the [4,095-bin readings](../README.md). At 8,191 bins prepare each of the three gratings directly in space. Confirm its grating number and purity, then measure the signed phase after two short dwells of free evolution. The hopping strength scales by four to keep the same local kinetic coefficient in physical units. The prediction below allows *any* positive strength.

| Mounted evolution | Original R | Forecast for the finer hopping ruler | Observed R on the finer ruler |
| --- | ---: | ---: | ---: |
| Nearest-neighbour scalar hopping | 1.847394–1.848108 | 1.961477–1.961660 | **1.961346–1.961793** |
| Massive positive control | 1.819343–1.820062 | 1.954314–1.954498 | **1.819551–1.819994** |

Intervals round outwards. A fixed massive dispersion predicts that R stays in the original interval. This passes on the massive control. The hopping branch instead follows its own independent prediction. Ada and Bea decode the same result on complete Level 4 and bounded Level 202. Their receipt clocks date delivery of the phase-instrument readings. The phase dwells, physical wall separation and free dynamics belong to the mounted chamber. The two sphere levels are separate checks of delivery. Both carry the same two spatial resolutions.

### What the refinement decides for OW-30

For this kinetic operator the frequency is b+K(1−cos(hk)), with positive K, spacing h and arbitrary common offset b. At k,3k,5k the sine difference identity gives R(h)=2 cos(2hk). At half spacing the **parameter-free prediction** is R(h/2)=√(2+R(h)) on the measured branch 0<hk<π/2. Repeated refinement makes R approach 2 at fixed nonzero k.

For a massive wave let f(k)=√(m²+c²k²), with finite positive gap m and speed c expressed in the same frequency and length units. Rationalizing the two differences gives

$$R_{\rm KG}=2\,\frac{f(3k)+f(k)}{f(5k)+f(3k)}<2.$$

This holds for every fixed k>0. A spacing-dependent offset or overall clock scale cancels from the ratio. Thus a sequence of finer copies of this monitored scalar hopping band cannot converge to that massive dispersion on a fixed physical interval. A low-momentum approximation at a single resolution can still pass at limited precision.

The obstruction extends to continuous-time scalar hopping on a uniform line with any fixed maximum number J of neighbour spacings and real reflection-symmetric couplings. Its frequency is a linear combination of 1 and cos(jhk), 1≤j≤J. Each is a polynomial of degree at most J in sₕ(k)=2(1−cos(hk))/h², since cos(jθ) is the jth Chebyshev polynomial in cos θ. Suppose calibrated frequencies converge to finite values at J+1 distinct nonnegative k. Their squared wave numbers are distinct, and sₕ(k) tends to k². The interpolation matrix therefore tends to an invertible Vandermonde matrix. The polynomial coefficients converge, even if the original couplings varied with h. Every limiting frequency in the interval has the form P(k²). If P(k²) agreed there with b+√(m²+c²k²), the polynomial (P(x)−b)² would equal m²+c²x. Its degree cannot be one. This covers the specified scalar single-band generator. Coupled internal components, dynamics with an independent time derivative, and a growing hopping range admit other limits.

**OW-30 remains Conditional.** On the native law, a free matter preparation, its phase and the calibration relating successive wavelengths and clock intervals still need to be established together. The [scalar phase and held-boost implication](../../../../openwave/PHASE.md) gives a separate route. A calibrated matter field obeying a second-order time equation could also pass the refinement test. The present buyer records resolve a difference between the two mounted evolutions.

Run `python3 -IBS read.py` for the independent interval check and `OPENBLAS_NUM_THREADS=1 python3 -IB acquire.py` for the acquisition.
