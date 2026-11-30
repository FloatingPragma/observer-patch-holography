# A spectrometer's excitation stays on two ports in free flight

An OPH observer can start with one sharply placed load and blank sample memories, prepare either of two previously specified wavelength analyzers, and release it on a connected board. With a matched fuel reference and a retry cap of 96, the probability of finding the load on port 9 or 11 is at least **0.999997291223** at every free exposure and every real contrast strength. This bound counts every unsuccessful preparation. Both ports have an exit. Changing the relative sign gives returns of 0.461707 and 0.398056 at exposure 37 on the 20-cell board. [Original spectroscopy task](../row_30_selective/PROTOCOL.md) · [Complete calculated probabilities](results.json) · [Preparation and tests](DESIGN.md)

## Reading the same excitation more than once

A station at port 5 can repeatedly locate a load within one analyzer’s two histories on a single release, preserving their relative phase. It reads the installed heads on seams `(0,5)` and `(1,5)`, then checks its own vacancy with the blank degree reference. Analyzer 14’s histories give the three-bit word `100`, analyzer 15’s give `010`. Each word selects exactly two histories among all 32 reachable configurations on the 20-cell board and all 70 on each refined board. Both tips give the same three readings. Within either pair, the equal-amplitude sum and difference each give the accepted word with certainty on an immediate read. The independent terminal signed reader clicks with probability zero on the sum and 1/8 on the difference. Of the 42 home-cell occupation and head tests, exactly one fixed triple isolates both pairs while preserving their coherence. Every one- and two-test menu fails. This minimality applies to separately recorded binary tests from that menu. [Native instruments and exhaustive menu](native_booth.py) · [Phase control](test_native_booth.py)

Let \(D\) denote one normalized signed difference, \(P=|D\rangle\langle D|\), and \(Q\) the rank-two projector for its accepted three-bit word. The full integer generator gives \(HD=(\kappa/2)D\) relative to the common energy offset. Since \(QP=PQ=P\), each accepted read preserves \(D\), and all seven other raw words kill it. For the product \(K\) of any finite sequence of free waits and accepted reads, \(K^\dagger P K=P\). Also \(K^\dagger K\succeq P\). Thus the probability of recording the accepted word at **every** appointment on one release is at least the signed population at launch, regardless of the number and spacing of appointments. Appending the independently calibrated destructive signed reader gives joint hit effect exactly \(P/8\). The proof also covers mixtures and a passive quantum reference. Each interim visit uses three retained classical bits, two collar-head readings and one echo/read/undo on the vacant reference. The other sample contacts are isolated during a read. Free exposure counts the waits between visits.

On the 20-cell donor board, the computed launch laws give a minimum protected weight of **0.9999995009** per original start across the 32 calibrated launches. The archived seeded multinomial previews of those laws give a simultaneous 99% lower confidence limit of **0.9941931** when passed through the witness decoder. The calculated protected weight and the finite preservation identity establish the all-appointments bound in the model. For observations at exposures 1, 7 and 37 followed by the signed read at 150, the smallest calculated probability of all three acceptances **and** the signed click is **0.1249999376**. Keeping the separate tip flags limits the corresponding probability to **0.0453554** across the same launches. A separate commissioning-exhaustion outcome uses the original denominator. At zero strength the spectroscopy clock is unresolved. The multinomial previews test the witness decoder and its uncertainty propagation on the donor board. The two carrier refinements establish the instrument identities. [Launch counts](donor_release.json) · [Test design](MONITORED_READ.md) · [Complete transcript replay](monitored.py)

The supplied single parity flag and the separately logged tip flags give identical immediate parity statistics on any input. The first preserves the relative sign, while the two retained tip records distinguish the components and destroy their coherence. The native three-reading station also distinguishes the two path prefixes. The generator identity proves persistence during unobserved flight as well as between observations.

From the OPH root, run `python -B -m model.candidate_laws.interval_echo.openwave.row_04_spectral.monitored` for the summary, or add `--full` for every intervening word and terminal outcome. The [offline simulator](simulator.html) runs the original independent-release experiment on the same one-load source. Download the HTML and open it locally to vary the strength, preparation, control and terminal exposure.

## Selecting the material and the two analyzer records

The wavelength spectrometer writes each seam with its arrow pointing out of the earlier port in ascending address order and starts its source at port 0. A hop reverses the participating arrow. The spectrometer compares 32 wavelength analyzers against all 31 distinct energies. Its primary 90% overlap criterion selects one two-dimensional match with squared wave number 1 and energy 4 above the specified origin at $\kappa=8$. The persistence test uses both matching analyzer columns, 14 and 15. The spectroscopy criterion fixes the two inputs without using subsequent home detection. [Public source at `44f7680df`](https://github.com/FloatingPragma/observer-patch-holography/tree/44f7680df55b4e68b89c301896df3e10237f046d/model/candidate_laws/interval_echo/openwave/row_30_selective) · [Enrollment and provenance](DONOR_RELEASE.md)

The excitation is one unit **together with its coherent change to the written arrows**. Its two components end at physical ports 9 and 11, with opposite amplitudes. The first analyzer reaches their common parent by the path $0,5$ and the second by $0,1,5$. These different preceding arrow records are part of the state. The complete reachable material on the donor board has 32 configurations in three cells. No bond is shuttered during flight. This object, its matter source and its two-port measurement differ from the two-load, eleven-neutral-write candidate in [OpenWave #749](https://github.com/openwave-labs/openwave/pull/749#pullrequestreview-6060088147).

## From a blank sample to the donor's material

One controllable local fuel converter writes the historical symmetric superposition of the two contrast signs of magnitude one. Its coin points out of the specified endpoint. Reversing the mount reverses endpoints, sign and coin together and preserves the full native seam law. A fuel measurement distinguishes a completed conversion from a blank seam. In the matched apparatus the occupied fuel rail gets the sample's native degree-reference energy. On the exact two-state input the addressed generator is

$$\begin{pmatrix}\kappa&G\\G&\kappa\end{pmatrix},\qquad G=64.$$

Both diagonal entries follow from the local operators, on different registers. The fuel is a preparation accessory. Its gain and pulse area $\pi/4$ come from the [collar reader](../../../contrast_memory_spherical_v1/collar.py). The transition probability is exactly $1/2$, independent of $\kappa$. A refusal leaves both endpoints vacant and the seam blank. A converter on bare, zero-energy fuel instead gives $\sin^2(\pi r/4)/r^2$, $r=\sqrt{1+(\kappa/2G)^2}$. This is at least $1/4$ on $|\kappa|\le128$, including all the magnitudes in the historical coupling sweep. No stronger uniform bound on this bare instrument is assumed. Other sample contacts are isolated during preparation.

The single load is kept on the board throughout. Two ordinary sharp swaps park it out of the way; a third, measured hop on a provisionally reversed arrow returns it to the root and sets that arrow to its required orientation. Every conversion occurs with vacant endpoints. All ten ordered choices of working triangle around port 0 lead to the same installed material at each size. The final free sample contains only the original load, native degree references and the material specified by the spectrometer. [Formation sequence](source.py) · [Full 99-state seam and 198-state fuel checks](local.py)

## A source that does not require the correct coupling as input

Fixed spectroscopy pulse durations depend on the material frequency. At $\kappa=8$ they prepare the two rays with protected weights above 0.999999999997. At $\kappa=1/2$ the same waits give two-port probabilities of **0.328879 and 0.378952** at exposure 37. At zero the load stays on its initial port. The five-query sequence uses local measurements in place of frequency-tuned waits.

Here an addressed native echo, a binary read of blank memory, and the inverse echo measure a projector $C_a=|p+a\rangle\langle p+a|/2$ on one allowed parent–child hop. The other child passes unchanged through its no branch. Reading the coin afterward resolves a sharp transfer, with probability $1/2$ from either end. Bounded such transfers reach the specified parent. In the coherent part of the preparation let $Q=I-|p\rangle\langle p|$ denote the local center-vacancy query against a blank degree reference. In chronological order query $C_a,C_b,I-Q,C_a,I-Q$. For the recorded answers yes, no, no, no, no the unnormalized output from $p$ is

$$ Q(I-C_a)Q(I-C_b)C_a|p\rangle=(|a\rangle-|b\rangle)/4.$$

Accepting no on the first query instead gives the positive-sign ray up to global phase, with the same $1/8$ probability. Each first refusal is recorded. A sharp read of the two terminal head bits places a refused source at $p,a$ or $b$; a bounded return can fail and then terminates the trial. The complete first-refusal probabilities, resolved by location, are in the receipt. Preparation uses no numerical value of the coupling. The observation appointments are supplied native exposures; no conversion to laboratory time is claimed.

With retry cap $N$, $E$ physical seams and $\ell=1$ or $2$ prefix hops, the original-start detection probability for the negative-sign source obeys

$$P_{\rm home}(t)\ \ge\ 1-(7/8)^N-(E+\ell+N)2^{-N}.$$

There are $E$ potential write timeouts, one commissioning hop, $\ell$ prefix hops and at most $N-1$ returns. The separate $(7/8)^N$ term accounts for no successful five-query word. For bare fuel replace $E2^{-N}$ by $E(3/4)^N$ on the stated strength range. The bound may be uninformative at small caps; the branch recurrence computes actual probabilities there. At $N=96$ the dominant loss is about $2.709\times10^{-6}$ from exhaustion. On the largest board the matched lower bound clears 0.94 first at $N=22$ and 0.98 at $N=30$. The conservative bare-fuel lower bound clears them at 43 and 47, respectively. The budget controls yield; an accepted source has the same signed ray for any positive cap.

Stopping at first success on the same initial load instead of imposing a cap terminates almost surely for matched fuel. It takes $2E$ fuel exposures in expectation. Once the load reaches the parent, the two signs each take eight attempts, nineteen five-word query steps and three leaf resets in expectation. The mean counts follow by summing the five first-refusal rows: their mass at parent, left and right is $1/2,5/16,1/16$. A finite cap needs none of this stopping-time idealization.

## Why the load stays, and what escapes

Write $A$ for the adjacency of actually flippable histories, $d$ for their degrees and $r=6-\deg_{\rm physical}$ for the original blank reference at the occupied port. Apart from the common seam energy, the free Hamiltonian on this sector is

$$H_\kappa=(\kappa/2)F,\qquad F=2\,{\rm diag}(r)-{\rm diag}(d)-A.$$

This formula applies at $\kappa=0$ without division. Each target consists of two terminal histories with the same parent and the same reference. Their signed difference $D$ satisfies $FD=D$ and $({\rm diag}(d)-A)D=D$ in integers. Their amplitudes cancel in the parent row; all other rows off the two tips vanish. The port observation contains the whole selected two-dimensional eigenspace. Any normalized preparation of fidelity $f$ within that space, including a mixture or one entangled with a reference, has home probability at least $f$ at every exposure. Thus persistence depends on the donor-selected material and the phase the source delivers, rather than the particular method of compiling that phase.

| Home probability at $\kappa=8$, exposure 37, including failures | Donor column 14 | Donor column 15 |
|---|---:|---:|
| Reconstructed signed analyzer | 0.999997291224 | 0.999997291224 |
| Opposite phase, same acquisition budget | 0.461706674836 | 0.398056302547 |
| Same prepared state, dephased at release | 0.730851983030 | 0.699026796886 |
| Same populations, rate-matched independent swaps | 0.374998776339 | 0.374999202737 |

The positive-phase controls cross the source cell boundary with probabilities 0.073053 and 0.044729 at that appointment. At zero coupling both flight laws are stationary and their agreement carries no discrimination. The two alternate orderings of the donor do not reach the named incoming histories. The donor also reported a staggered definition of spatial phase, with five spectral matches instead of one; it is separate from the primary wavelength measurement.

**A terminal measurement of the phase and the path prefix.** A two-port location count alone cannot tell the two histories apart. On a fresh released copy, read the head bit on (0,1), reverse the five queries, and read parent occupation. Neither leaf is measured during the successful comparison. In the full accessible sector the click effect of this reader is exactly $|D\rangle\langle D|/8$ for the chosen normalized signed ray and prefix. At strength 8 and exposure 37 it gives 0.124999661403 over original starts on the matching source, 0.062499830702 after dephasing, and zero on the other prefix or initial positive sign. All failed comparisons and all preparation refusals are kept. [Selective effects and complementary records](phase_reader.py) · [Terminal records](phase.json)

| Native cells | Written seams | Complete reachable configurations | Worst all-exposure lower bound, bare fuel, magnitude at most 128 |
|---:|---:|---:|---:|
| 20 | 630 | 32 | 0.999997290585 |
| 80 | 2,520 | 70 | 0.999997288669 |
| 320 | 10,080 | 70 | 0.999997281006 |

Only the first board supplied the donor's original spectral selection. The other two test the same fixed preparations on different physical carriers. All physical port probabilities are retained using a sparse address list with exact zeros on unreachable ports. Source refusal categories are disjoint from terminal address reports. Summing the tip bins gives the observer's two-port measurement; a simulator path is never an input to that reader.

In a separate source control, the same five interrogations prepare both signs at **every** pair of accessible children with a degree-five common parent. On 20 cells there are 14 such forks. All twelve outside the donor's two fall below 94% at strength 8 and exposure 37, despite the same exact preparation yield. The lowest signed return is 0.099957. On each larger board there are 36 forks; six exact signed eigenrays include **four not enrolled by the donor**. For example a signed wave on ports 45 and 47 at the same energy gives zero reading on 9 and 11. The persistence bound concerns the two transferred rays, not the full refined energy band. [All-fork test](forks.py) · [Source branches at five budgets](budgets.json)

## Calibrated spectroscopy launch and matched flight controls

A local clock times a marked contact and reads the first resolved transfer on its increasing half-cycle. Its counts set the duration unit for **all 32 spectroscopy words** independently of the flight detector. Across sixteen signed strengths from magnitude ½ to 128, all 512 prepared waves pass the spectroscopy fidelity criterion of 98%. The smallest simultaneous fidelity lower estimate is 0.99993747 under the declared binomial calibration model and numerical allowance. Every enrolled two-port return at exposure 37 exceeds 0.99999962 conditional on material preparation. At zero strength the marked contact gives no clock. The five-query source covers that case. [Clock calibration](CLOCK_TEST.md) · [Calibration counts and numerical allowance](clock.json)

Releasing both original analyzer words after calibrated commissioning gives a conservative all-time two-port detection bound above **0.9999994989** across the sixteen nonzero settings, with commissioning failures counted. The raw signed click is an eighth of the conserved signed projector, and its smallest calculated probability is 0.124999937619 per original launch. A separate simulated launch bank gives a simultaneous 99% lower limit of 0.9941931 after applying this exact detector calibration. The two preparation methods keep their own probabilities and clock domains. [Integrated release protocol](DONOR_RELEASE.md) · [Signed launch and flight records](provenance/README.md) · [OpenWave filing assessment](../review_packets/preparation/row_04/README.md)

Removing one native degree reference at a tip only during flight keeps the original prepared waves and the terminal detector fixed. At exposure 37 all 32 altered launches fail the 0.98 gate. Their largest signed weight is 0.514994 and their largest two-tip occupancy is 0.744750, rounded upwards. The same treatment at exposure zero changes neither read. The control isolates a physical flight term in the persistence implication. [Adverse control and full original denominators](../review_packets/preparation/acceptance_review/reference_control.json)

## Reproduction

From the repository root with the `model/requirements.txt` environment:

```sh
python -B -W error -m model.candidate_laws.interval_echo.openwave.row_04_spectral.experiment
python -B -W error -m model.candidate_laws.interval_echo.openwave.row_04_spectral.budgets
python -B -W error -m model.candidate_laws.interval_echo.openwave.row_04_spectral.transfer_clock
python -B -W error -m model.candidate_laws.interval_echo.openwave.row_04_spectral.phase_reader
python -B -W error -m pytest -q model/candidate_laws/interval_echo/openwave/row_04_spectral
```

The first command compares the pinned donor, reconstructed material, complete reachable sectors, source failures and loss controls with the archived probabilities. `--record PATH` creates a first record at a fresh path. The [choice ledger](CANDIDATE.md) distinguishes conditions fixed by the old spectrometer from the preparation apparatus and disclosures for a candidate decision.
