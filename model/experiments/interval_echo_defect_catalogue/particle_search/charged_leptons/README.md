# Charged leptons on the eight-site spin ring

The two signs of the strongest electron candidate have exactly related propagation amplitudes on the supplied contact ring. A receiver that combines two adjacent spin drains distinguishes the signs by their interference. The ring can accommodate at most one of the three distinct charged-lepton masses on a common scale. Its largest possible heavy/light energy ratio is **9.5543084–9.5543086**. Even the closest physical pair, tau and muon, has a ratio above **16.8168** across the reported mass uncertainties. [Signed-spin source](../../../../candidate_laws/interval_echo/openwave/electron_field/lepton_family/theorem_interfaces/interacting_chain/independent/README.md) · [Finite experiment](results.json) · [Particle Data Group lepton table](https://pdg.lbl.gov/2026/tables/rpp2026-sum-leptons.pdf)

The material can carry multiple charge defects on one spin-bearing arrival. On 8.154% of the selected local charge-and-spin events, observers count an extra opposite-sign pair. The spin retains entanglement with and without that pair. After observers record an adjacent three-defect pattern and release it, a second aperture sometimes recovers its full translated word. At the later wait, its third charge matches the translated first position more often than independent arrivals predict. The distant spin port misses the entanglement threshold on those returns. [Charge census and neutral-host controls](extra_pairs/README.md) · [Two appointments on the same material](extra_pairs/README.md#two-appointments-for-one-charge-pattern)

## A receiver for the conjugate phase

Start from the alternating spin preparation, select its half-filled ground, operate the local spinor pump at site 0, and apply the source's binary energy pass. At the fixed wait 149, a path qubit selects one of the calibrated spin drains at sites 4 and 3. The two arms return to the same neutral ground and spin memory. Recombining them gives a plus and a minus port. This terminal ground-return read uses a different receiver from the published local charge-and-neighbor-spin Bell measurement.

| Material added or removed | Plus port per million original starts | Minus port per million original starts |
| --- | ---: | ---: |
| One unit added | 46.94 | 120.45 |
| One unit removed | 120.45 | 46.94 |
| Random relative arm sign, either source | 83.70 | 83.70 |

On injection the simulated banks give 6,283 plus-port and 15,975 minus-port successes in 134,217,728 starts. On removal the counts are 16,382 and 6,308. The receipt retains each refusal and simultaneous 99% count intervals. Reversing the hopping sign with both drain wires fixed swaps the bright port. The two hopping signs are equivalent under a staggered change of site phase when the wires are changed along with them. With the pump off, number conservation forbids a terminal ground return.

At site $x$, particle–hole conjugation takes an up-spin creation to $(-1)^x$ times a down-spin removal. Its other spin column has the opposite overall sign. The executable checks this transformation on the integer Hamiltonian and every pump and drain. With the half-filling reservoir correction, it preserves the transfer energy. Consequently the two signs have equal individual drain rates, while draining on adjacent sites reverses their relative amplitude. Applying a calibrated minus sign on the odd arm restores the conjugate comparison. Full sparse evolution at 149 reproduces the bounds obtained from the two measured energy lines. [Experiment and integer operator checks](measure.py)

## A ceiling on every charged formation line

Measure transfer from the same half-filled ground with the specified chemical potential $U/2$, where $U=1$. Seven or nine fermions give the singly charged sectors, each containing 11,440 occupation words. Every half-integer spin multiplet contains a spin projection $+1/2$, so the seven-fermion block with four up and three down includes every energy. Complementing the four up-spin occupations and staggering the down-spin orbitals sends the hopping to its negative and sends double occupation $D$ to $3-D$. The resulting exact identity $J H J^\dagger=3I-H$ fixes the top line from the measured bottom line. Particle–hole conjugation gives the same corrected transfers for nine fermions.

The corrected bottom and top are **0.395474289** and **3.778483361** in the ring's energy units. The table varies each physical mass within its quoted uncertainty. The lowest ratio uses the lower heavy mass and upper light mass. Every pair exceeds the ring's ceiling under any positive unit conversion. [Masses and uncertainties used in the calculation](../../../../candidate_laws/interval_echo/openwave/electron_field/lepton_family/arrival_spin/anchor_spectrum.json) · [Particle Data Group lepton table](https://pdg.lbl.gov/2026/tables/rpp2026-sum-leptons.pdf)

| Physical mass ratio | Enclosure across quoted mass uncertainties |
| --- | ---: |
| Muon/electron | 206.7682781–206.7682873 |
| Tau/electron | 3477.1891352–3477.5413887 |
| Tau/muon | 16.8168396–16.8185441 |

This bound uses the charged formation energy relative to the specified host and reservoir. Larger volumes or a different energy reference require their own calculation. The compiled three-character field uses its own family phase and apparatus. To identify the light excitation individually, observers need a common electromagnetic charge calibration and a light rest and recoil line on the spin-carrying preparation. [Compiled family](../../../../candidate_laws/interval_echo/openwave/electron_field/lepton_family/theorem_interfaces/README.md)

From the research repository root, replay both signs and all count banks with

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  .venv/bin/python -B -W error -m model.experiments.interval_echo_defect_catalogue.particle_search.charged_leptons.measure
```
