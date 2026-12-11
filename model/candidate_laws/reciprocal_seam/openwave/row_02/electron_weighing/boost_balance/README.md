# Impulse mass of the stationary negative tag

The calculated impulse mass of the selected stationary negative tag is **1.1341652040** in rim and neutral-dimer units. Halving both the charged–empty exchange coefficient and the electric-energy coefficient doubles the mass to **2.2683304080**. The first result follows from the stationary packet's response to a phase kick. The coefficients in the second calculation preserve that packet and halve its response. [Stationary mode and numerical error certificate](../INERTIA.md) · [Calculation](measure.py)

A NumPy PCG64 stream with seed **490227** generates an example tape from the calculated outcome probabilities. On this tape the decoder returns **1.12699–1.14309** and **2.25087–2.28426**, respectively. These are simultaneous 99% sampling intervals for the simulated counters. Their coverage tests the sampler and decoder. This package contains no independent timed acquisition of either mass, the work or the current. [Generated tape](balance.json) · [OpenWave guidance on draws from a computed law](../../../../../../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#740-do-not-present-draws-from-a-computed-law-as-measurements)

## Source and calculation

The booking uses the `20261203-electric-seams-v1` release, Level 202 r7904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Owners 1557806150 and 1557806151 select the strict negative birth. The loader brings its lower single to the ten-gate rim starting at 1557806850 and enrolls its companion at the neutral reference. A supplied lowest-line filter selects the real stationary packet $g$ of the c4 release, with one field action per material action. The pinned Collider replay verifies the sharp charged swap columns, their reciprocal flux changes and the corresponding electric costs $\sum F^2/36$ along the retained windings. The coherent preparation and port probabilities are calculated separately from these columns. [Source and loader](../NATIVE.md) · [Collider replay](native.mjs)

A site plate applies a phase proportional to its rim address $r$ when its load is one. As the winding coordinate $n$ and $r$ agree modulo ten, integer settings $k$ implement $D_q=\exp(iqX)$ with $q=2\pi k/10$. The charge carries its flux across the seam on each hop. The dressed nearest-neighbour hopping entries are $-J/2$. The diagonal kick preserves the load, field and position probabilities, so the change in mean work $W$ comes entirely from exchange. The oriented material velocity is $v=i[H,X]$. Positive velocity points toward increasing $r$. Direct evaluation gives

$$
C_0=\sum_n g_ng_{n+1},\qquad A=JC_0,\qquad
W(q)=A(1-\cos q),\qquad u(q)=\langle v\rangle_{D_qg}=A\sin q .
$$

The impulse mass $1/A$ is the reciprocal of the initial slope $\partial_q u|_0$. With $J=1$, the certified stationary-mode calculation gives $A\simeq0.88170577$. On the changed law, halving both coefficients gives half the generator up to a common energy shift. The lowest eigenvector and normalized port probabilities are preserved. The changed exchange coefficient is symmetric in the endpoints and constant along all 49 sharp native exchange columns. The neutral reference retains its original gain.

## Generated port and holdout checks

On an accepted copy, a fair selector enables either the even or odd matching of five dressed bonds. If the adjoining word amplitudes are $a,b$, the two joint address-sign probabilities are $|a\pm b|^2/4$ on X or $|a\mp ib|^2/4$ on Y. They include the matching probability. Relative phase plates, a balanced dressed exchange and stock reads define the intended instrument. X gives the real exchange coherence $C$ and Y the oriented current $S$. The tape generator also samples the other births and filter refusals in every terminal bank.

The decoder sees the paired buttons, idle outcomes and calibration counters, with numerical kick angles hidden. Owners 1557806863 and 1557806861 specify the neutral reference dimer. A field-parked charged link has the same exposure. For each of these two simulated calibration banks, $2\arcsin\sqrt{p}$ gives the angle on the commissioned first rising branch. Their ratio on the tape gives **0.99970–1.00024** for printed $J=1$ and **0.49971–0.50025** for changed $J=1/2$. The calculation assumes that the calibrated charged link shares its gain with every enrolled charged release bond.

Eliminating $q$ yields $u^2+W^2=2AW$. With the normalized even work $w=C_{\rm idle}-(C_++C_-)/2$ and odd current $s=(S_+-S_-)/2$, the decoder computes $m_{\rm imp}=2w/[J(w^2+s^2)]$. Each terminal and calibration bank starts with $2^{29}$ simulated attempts. The stated tape intervals use Hoeffding bounds conditional on the admitted count and a union bound over 34 means. The $10^{-8}$ numerical allowance per mean covers the certified ground-vector error and rounded port probabilities. A randomized alternating-site sign erases nearest-neighbour coherence while preserving the sharp stock and flux probabilities. The corresponding tape intervals contain zero work and current change, leaving the dial unresolved.

| Generated tape bank | Excess work, reference units | Oriented velocity, steps per reference action | Squared normalized speed forecast from training and held X | Squared normalized speed decoded from held Y |
| --- | ---: | ---: | ---: | ---: |
| Training | 0.16767–0.16932 | 0.51765–0.51871 | — | — |
| First holdout | 0.60835–0.61022 | 0.83794–0.83916 | 0.69282–0.71210 | 0.70255–0.70386 |
| Second holdout | 1.59392–1.59632 | 0.51778–0.51884 | 0.24342–0.28946 | 0.26826–0.26907 |

For each holdout the decoder predicts $s_h^2=2C_0w_h-w_h^2$ using the training interval and the held X counters. It then checks the two opposite sign assignments against the separate held Y banks. Only positive forward current and negative inverse current survive on this tape. Shifting both current banks equally can preserve the squared half-difference while causing the separate sign checks to fail. The squared-speed check compares draws generated from the same stationary law. [Tape decoder](measure.py) · [Altered-tape tests](test_measure.py)

The stationary-mass readout requires the idle current interval to contain zero. The printed coherent preparation also commissions both holdout pairs. Each pair must admit the squared-speed prediction and one assignment of opposite currents to its two signed banks. A failed comparison withholds the mass while retaining the training and holdout readings. The changed-law and randomized-stagger panels commission only the training pair.

## What the two branches exclude

For $q=\pi/5$ and $\pi-q=4\pi/5$, set $P|n\rangle=(-1)^n|n\rangle$ and let $K$ take complex conjugates in the joint stock and seam-word basis. Then $PK\,D_qg=D_{\pi-q}g$. The bounded material velocity connects only opposite parities and is purely imaginary. Both $K$ and $P$ reverse its sign. Their product fixes $v$ and its real spectral projections. The two preparations therefore have the same probabilities for every spectral interval of material velocity. Their position, flux and address-resolved Y probabilities also coincide. Their X interference terms have opposite signs. [Independent matrix and port calculations](test_measure.py)

The **calculated work difference** is $2A\cos(\pi/5)\simeq1.42663$ reference energy units. Any model assigning mean energy on these preparations solely through the expectation of one common function of this material velocity, with the same offset, predicts zero. This excludes that explanation on this rim and these two preparations, including a fixed-mass relativistic kinetic energy on its velocity domain. The corresponding seeded tape interval is **1.42547–1.42778**. The exclusion follows from the calculated difference and velocity symmetry.

The same additional forward/inverse buttons on both preparations give half the velocity difference $A\cos q\,\sin(\pi/5)$. The calculated values are approximately **+0.41928** and **−0.41928**. The generated probe-tape intervals are **+0.41875 to +0.41976** and **−0.41977 to −0.41876**. Thus an intervention can distinguish preparations that the initial material-velocity distribution leaves tied.

This impulse mass characterizes the trapped packet. Any common rest-energy offset cancels from the work difference and commutator. Conversion to laboratory units requires an independently measured rim length, action scale and reference energy. Assigning the electron name to the tag also requires an observer-level species identification. [Species and rest threshold](../THRESHOLD.md) · [Stationary dipole calculation](../INERTIA.md)

## Reproduction

The first command verifies the pinned Collider WASM and electric reader, the 72 oriented sharp exchange columns, the 71 finite-winding electric costs and the calculated X/Y probability tickets. It also regenerates the seed-490227 tape. The second runs the matrix, detector and altered-tape checks.

~~~sh
python -m model.candidate_laws.reciprocal_seam.openwave.row_02.electron_weighing.boost_balance.measure --verify --collider /path/to/large-defect-collider
python -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/electron_weighing/boost_balance
~~~
