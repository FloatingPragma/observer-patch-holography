# Charged-lepton dispersion from moving modes

Two observers fitted a rest frequency using three *moving* modes, then tested it against a separate zero-momentum reading. On the $128^3$ chart the fits give **1.00049 and 0.99985** for the first triplet, and **0.38253 and 0.38284** for the second. Both predict the zero-momentum readings within counting uncertainty. Coherent spatial transfers are supplied. With the same local gates and the transfers switched off, the receivers find the same rest oscillation at every momentum. [Detector records](results.json) · [Replay](__main__.py) · [Chart and source specification](../../mamenas_visser/CLOCK_FIELD.md#releasing-a-mamenas-visser-defect-in-three-spatial-dimensions)

| $128^3$ chart at time $1/4$ | Rest frequency from moving modes, lab A | Lab B | Absolute rest frequency on the positive-phase branch, A / B | $v^2$ from moving modes, A / B |
| --- | --- | --- | --- | --- |
| First triplet with spatial transfers | 1.00049 [0.99434, 1.00661] | 0.99985 [0.99369, 1.00597] | 1.00035 / 1.00001 | 0.249914 / 0.249919 |
| Second triplet with the same transfers and booking | 0.38253 [0.36635, 0.39806] | 0.38284 [0.36667, 0.39835] | 0.38211 / 0.38168 | 0.249988 / 0.249983 |
| First triplet, native gates only | 1.00010 [0.99637, 1.00383] | 0.99990 [0.99616, 1.00362] | 1.00014 / 0.99990 | $-0.00000043$ / $+0.00000124$ |
| Spatial transfers with zero-contrast gates | [0, 0.11376] | [0, 0.11422] | 0.00002 / 0.00018 | 0.249997 / 0.249995 |

Intervals use simultaneous 99% counting coverage, rounded outwards. In the native arm the two slope intervals span zero, respectively $[-0.0000323,0.0000315]$ and $[-0.0000307,0.0000331]$. On the routed arms the effective inertial mass in chart units is $m=\sqrt b/v^2$ for $\hbar=1$. The first-triplet results are **4.0033 [3.9776, 4.0290]** and **4.0007 [3.9749, 4.0264]**. The second-triplet results are **1.5302 [1.4650, 1.5928]** and **1.5315 [1.4664, 1.5940]**. The flat native dispersion supplies no inertial mass by this method. These are simulated draws on the declared chart. The booking for the first triplet targets a rest frequency of one, and the comparable rod and time unit outside this chart require independent calibration.

## Which lepton the observers can identify

The routed chart supports **two internal mass scales** and conjugate circular modes of equal absolute frequency in each. At rest lab A reads $-1.00020$ and $+1.00035$ for the first pair, and $-0.38209$ and $+0.38211$ for the second. These signs are phases relative to a prepared coherent vacuum. They give no electric-charge sign. The mass ratio of the programmed onsite gaps is $(3+\sqrt5)/2\simeq 2.618$, compared with about 206.77 for muon/electron and 16.82 for tau/muon. **Electron, muon and tau, and their antiparticles, have no individual identification from these records.** A charged track with independent recoil and a species-sensitive production or decay tag would distinguish them. [Particle Data Group lepton measurements](https://pdg.lbl.gov/2026/tables/rpp2026-sum-leptons.pdf) · [Localized material-sign comparison](../../../candidate_laws/mamenas_visser/openwave/row_02/README.md)

## Testing repair effort

Before spreading a localized mode, simulated SWAP readers compare its occupied circular rail with the axial bulk rail on the same seam. Both triplets give the exact squared mismatch $2$, with raw readings **1.999921 and 1.999934**. On the $128^3$ dispersion run each station gets sixteen bookings and the same sum of booked squared contrasts, **0.015116334**, in both triplets. With those equal readings the rest frequencies differ by a factor of 2.618. Neither the preparation mismatch nor this booked effort identifies a universal mass on these arms. Switching off the supplied spatial translations keeps the booked effort and removes the measured dispersion slope. Mechanical work per translation or per seam service has no independent calibration here.

## What the receivers measure

The comparisons use meshes $N=64,128$ and both signs of each of the three coordinate axes. On fresh copies from each source lot, a spatial interferometer compares the prepared beam with a one-site translation along its axis. Two quadratures resolve a unique integer winding on the periodic chart. Both labs recover magnitudes 1, 2 and 3 on both meshes. The widest $N=128$ winding interval is 0.00845 turns wide. These decoded momenta enter the fit. The chart length that converts winding to wave number is supplied.

Both labs run to chart time $1/4$ on their own accepted tick tapes. At each momentum the receiver chooses the rail and internal mode uniformly, prepares it in superposition with the axial vacuum, and counts positive, negative and complementary interferometer outcomes. Zero-momentum tests retain the sine as well as the cosine for the two signed modes. A second, shorter exposure checks that the frequency fits the first positive phase branch. The known finite generator and the two exposure windows specify the branch used here.

In the cosine bank the signed mean is the real part of the enrolled return amplitude. A transition to another internal mode is recorded as a complementary outcome. For a single axial momentum, the two-tick matrix has a common cosine for the four internal launches. With $h=1/N$, $\Delta t=2/N$ and onsite angle $g$, it obeys $\cos(2\Delta t\,\omega)=\cos(2g)\cos(2hk)$ on the routed chart. The code checks this identity against the actual composed seam gates and translations. The reader infers $\omega=\arccos(\overline X)/t$ on the resolved branch, then fits $\omega^2=b+v^2k^2$ with both coefficients free. Each of the three nonzero windings contributes equal weight. A simultaneous Hoeffding bound propagates from the signed frequencies through the linear fit. The independent rest cohort supplies its own two quadratures and phase interval. A direct position-space test checks the finite Fourier reduction. [Implementation and tests](test_dispersion.py)

The finite-mesh curvature biases the first-triplet fitted $v^2$ below the continuum value $1/4$ by **0.00033432** at $N=64$ and **0.00008194** at $N=128$. The corresponding biases in $b$ relative to the booked rest frequency squared are **0.00053154** and **0.00003219**. The counting intervals describe the finite experiment. The exact two-tick audit supplies this separate discretization comparison. In the zero-booking control the measured slope is compatible with $1/4$ while the rest bank resolves zero within its uncertainty.

## Replay

```sh
OPENBLAS_NUM_THREADS=1 python -B -m model.experiments.mamenas_visser_family_measurements.charged_leptons --check
OPENBLAS_NUM_THREADS=1 python -B -m pytest -q model/experiments/mamenas_visser_family_measurements/charged_leptons
```
