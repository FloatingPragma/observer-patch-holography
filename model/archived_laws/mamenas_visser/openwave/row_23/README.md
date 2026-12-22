# Does the measured coupling change near the material core?

**OW-23 earns local Partial.** Restricting the spatial modes changes the interaction coefficient needed to predict an independent receiver. In the odd channel its first 10% change occurs near the measured radius. A second experiment keeps the complete aperture open and varies the physical winding and momentum transfer. All 1,752 measurable returns agree with one independently clocked local interaction. All 1,200 informative measurements in the core window bound its complex change below 1.92%. The material coefficient and its optical interpretation are settled for this preparation. An intrinsic running force coupling on Mamenas–Visser remains open. [Registered design](DESIGN.md) · [Cutoff measurements](results.json) · [Fixed-aperture measurements](momentum_results.json) · [OpenWave criterion](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#L127)

## Where the measured scale comes from

Two magnetic addresses occupy adjacent ports 0 and 1 on an otherwise uniform triplet. Independent local spin and address counts give a midpoint rms radius of [0.5, 0.500031] edge lengths on the full 320-cell board. The other boards are the native cell and 20- and 80-cell federations. The spatial interferometer uses a geometry-selected circuit of 6, 29, 64 or 128 links. A one-link phase comparison calibrates the wavelength. Three SWAP signs on fresh stocks commission the marked seam. Trials and unsuccessful attempts are retained. The two material hands receive the same posted orientation and contrast. A relative transition at the core advances by 2.6180 radians per radian of the other triplet's hand. Halving its turn alone gives 1.3090. Halving both restores the ratio. The phase-sensitive input, circuit mode preparations, readout and repeated use of the posted setting are supplied apparatus. The radius is measured in native edge lengths. [Source, clock and spatial instruments](instrument.py) · [Two-lab raw cutoff counts](counts.json.gz) · [Registered seam](../../SPEC.md)

## A coefficient for the retained modes

At each spatial cutoff, the observers enroll an even or odd superposition at the two core sites. A geometrically stopped Ramsey measurement reads the complex overlap with the launch reference. Its linewidth is set from the other-sector clock. They fit a coefficient on the core impulse, then predict the return of a fresh superposition launched at the two outer neighbors. Let \(\ell\) be the retained norm squared of the calibration impulse, \(b=s^{-1}-1\) the positive linewidth parameter from per-visit survival \(s\), \(d=e^{i\gamma}-1\) the measured local interaction, and \(x\) the normalized held wave's weight at the core. The matched coefficient \(v\) and held return \(A\) obey

\[
v(\ell)=\frac{bd}{b-(1-\ell)d},\qquad
A=1+\frac{xv}{b-\ell v}=1+\frac{xd}{b-d}.
\]

The two retained endpoint weights follow from the supplied coherent spatial filter. Its application occurs at preparation and readout. For nonzero \(b,d\), distinct values of \(\ell\) force distinct coefficients. A separate local Ramsey bank measures \(\gamma\) before either spatial receiver is tested. The time-capped detector reports timeouts as a third outcome and propagates the residual tail into each complex interval. [Checked finite implications](CutoffReturn.lean) · [Independent finite-matrix and count tests](test_running.py)

All 920 original native held returns agreed with the cutoff-matched estimate and also with the single bare-phase forecast. Freezing the coarse coefficient missed 607. The weakest original odd wave on 320 cells left 41–59 cutoff comparisons unresolved. Two independent follow-up runs increased the number of enrolled calibration stocks according to the filter admission before observing these new waves. They kept all original results. All 256 fresh held readings again agreed with both forecasts. The coarse freeze missed 212. The table shows the first resolved 10% change of \(|v|\) from the lowest nonempty shell on 320 cells, with intervals rounded outward across both laboratories and the full-board radius uncertainty included. [Every cutoff, readout and prediction](counts.json.gz) · [Crossings and off-circuit radius bounds](results.json)

| Linewidth per clock radian | Even channel \(kR\) | Odd channel \(kR\), fresh precision runs |
| --- | --- | --- |
| 1 | [0.07356, 0.09803] | [0.59569, 0.63444] |
| 2 | [0.14672, 0.17098] | [0.70710, 0.74100] |

The prior core window is [0.5, 2]. The odd channel also lands inside it on the intermediate boards. The even channel crosses below it, and both crossings move with linewidth. Interval Echo's separately tested cutoff interaction crossed below \(kR=0.185\). The Mamenas–Visser odd-channel onset is the closer match on this particular measurement. OpenWave's published M5 assessment also gives partial credit for resolving a form factor at the core radius and leaves the identification of a running coupling open. [Interval Echo's separate experiment](../../../interval_echo/openwave/row_23_coupling/README.md) · [OpenWave's reviewed example](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#L189)

## What survives at fixed spatial resolution?

Two further simulated laboratories opened the full aperture, independently surveyed the marked material and launched four types of wave. They measured forward and reversed-winding overlaps and the self-returns of the two standing combinations. The forward scan varies the incident wavelength. The reversal and standing comparisons use the wavenumber separating opposite modes. Both scales come from one-link counts. The clock counted one or three visits, with a separately measured blank for every reading. All these modes have the same blank quasienergy in this stationary optical section. Their spatial coherence is prepared. [Complete acquisition and inference](momentum.py) · [Momentum and spin records](momentum_counts.json.gz)

For any launch \(a\), receiver \(h\) and core \(C\), the native optical section acts by \(e^{i\gamma}\) at the two marked sites and acts trivially elsewhere. The measured consequence after \(n\) visits is

\[
\langle h|U^n|a\rangle-\langle h|a\rangle
   =(e^{in\gamma}-1)\sum_{j\in C}\overline{h_j}a_j.
\]

The right-hand spatial factor comes from independent address and spin counts weighted by the launched and received modes. Dividing by it, with its uncertainty carried through, isolates the complex interaction where the factor is resolved. On 320 cells the one-visit reversal amplitude fell from about 0.01330 at winding 1 to 0.00942 at winding 16 and was consistent with zero at winding 32. The two-site form factor vanishes exactly at that last setting. Eight of the 1,760 total readings across both labs are dark at such zeros. They stay in the receipt. The other 1,752 are compatible with the independently measured local phase. This identity applies to any spatial pair on the commissioned optical section, including modes outside the measured menu. [Finite factorization](CutoffReturn.lean) · [Bare-hand forecasts, limits and zeros](momentum_results.json)

| Fixed-aperture native measurements in the core window, both labs | Settings | Resolved | Largest simultaneous upper bound on complex change from the independent clock |
| --- | ---: | ---: | ---: |
| Native cell | 28 | 28 | 0.012% |
| 20 cells | 160 | 160 | 0.407% |
| 80 cells | 336 | 332 | 0.482% |
| 320 cells | 684 | 680 | 1.919% |

A changed contact multiplies the two-site antisymmetric component by an additional half-turn of the local phase. It supplies coherent exchange at the contact. All 304 odd standing-wave comparisons in the core window detected a change above 10%, and all 304 even controls in that window remained consistent with the original phase. The interference apparatus can therefore resolve a changed interaction even where the full-aperture native response stays constant. Each acquisition family has its own simultaneous 99% counting coverage conditional on the published settings. A force interpretation needs an identified current and interaction which continue to show scale dependence under an independent change of spatial probe on the same material. The experiment settles the stated single-excitation section and leaves a different native many-body medium available for testing. [Changed-contact measurements](momentum_results.json) · [Original criterion and treatment of a selected Wilson coefficient](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#L459)

## Replay

From the RER root run both replay commands to regenerate counts in memory and compare the archived values, then check the independent finite-circuit tests and four Lean identities.

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_23 --check
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_23.momentum --check
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_23
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_23/CutoffReturn.lean)
~~~
