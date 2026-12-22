# A neutral tag can revive locally without arriving at another port

The two observers recovered the initial neutral tag after twelve native service words on **more than 99.97% of starts in each of two complementary bases**. A classical three-address cycle also returned every ordinary tag, but passed only about one third of the complementary tests. At native receivers one to three seams away the marked input never arrived. Adding coherent exchange transmitted both complementary encodings through the very same local gates. This separates coherent internal dynamics, spatial transport and weak-daughter identification on the tested material. [Preregistered alternatives](PROTOCOL.md) · [Counts, order predictions and refusal records](results.json)

## Which predictions survived

The source uses port 3 of level-13 cell 0. One word \(F\) consists of its 18 chronological incident bookings, with nine active turns, including its actual gateway services. The source substitutes fresh neutral tag polarizations on the fixed public tape. The reverse word \(B\) applies the same oriented gates with their appointment order reversed. In a real triplet these words are rotations. Each lab measures their columns from three independent spin preparations and three analyzer axes. The lab separately estimates a classical transition matrix from the three ordinary tag launches after each single word. Both models predict fresh held histories using their measured single-word inputs. The archive operator motivated the choice of twelve words before any detector counts were drawn. [Archived cell bytes](../../nucleons/archive_cell.json) · [Registered service](../../../../candidate_laws/mamenas_visser/candidate.py) · [Instrument and reader](__main__.py)

| Held test | Observer A, ordinary tag frame | Observer B, ordinary tag frame |
| --- | --- | --- |
| Measured rotation angle, \(F\) and \(B\), radians per word | 2.61936 and 2.42389 | 2.61988 and 2.42393 |
| Largest tag probability change when \(FB\) is replaced by \(BF\) | 0.63326 | 0.63269 |
| Mean ordinary-tag return after \(F^{12}\) | 0.99975 | 0.99975 |
| Largest error of the classical transition prediction at \(F^{12}\) | 0.66662 | 0.66669 |
| Source \(F_Z+F_X\), simultaneous 99% lower bound | 1.99388 | 1.99392 |

Across both observers, all held words and both conjugate settings, the largest error of the coherent prediction was 0.00116. The measured ordinary tag transition after twelve words departed from the fitted classical model by at least 0.5630 in one channel, after carrying uncertainty from the one-word training counts. In the direct phase-erasing control, an unread complete tag measurement followed each full word. The mean ordinary and complementary returns then both approached one third. For fixed real seam gates, replacing both source and detector frames by their complex conjugates exactly preserves every tag probability. The order difference therefore diagnoses noncommuting rotations; comparing the two conjugate frames gives no CP-odd signal on these preparations.

## Why the complementary test matters

Each input basis has three equiprobable labels. \(F_Z\) and \(F_X\) are the fractions with the correct label at the receiver when it measures the matching basis. The bases are \(Z\) and \(Z\mathcal F_3\), with \(\mathcal F_3\) the three-address Fourier transform. The service receives the prepared system and a fixed booking tape. Basis and preparation labels supply no separate information to the service. A refusal scores zero.

For each basis \(b\), form the reference-output matching projector onto the three vectors \(\overline{b_j}\otimes U b_j\), where the same receiver frame \(U\) is used for both bases. Direct Fourier orthogonality gives \(P_ZP_X=P_XP_Z=|\Omega_U\rangle\langle\Omega_U|\), with \(\Omega_U=\sum_j |j\rangle\otimes U|j\rangle/\sqrt3\). The commuting-event bound implies a channel’s overlap with this maximally entangled ray is at least \(F_Z+F_X-1\). A measure-and-prepare channel produces a separable reference-output state, with overlap at most \(1/3\) by Cauchy–Schwarz. Thus \(F_Z+F_X\le4/3\) for every such channel, including lossy ones. The native 12-word score exceeds that bound in both labs and both frames. The conclusion is about a calibrated quantum input instrument and a memory receiving only that input. It does not require inferring coherence from a simulator snapshot. [Finite commuting-return bound](../../../../../Lean/EventAlgebra/ComplementaryReturnBound.lean) · [Independent qutrit calculation with an erasure outcome](test_revival.py)

## What reaches the charged-daughter detector

After one source word, the flight path is \(3,8,1,0\), with graph distances one, two and three. The three actual first-sweep archive signs are negative, positive and negative, respectively. On the native product service every opposite-sector receiver retains its own sector, so it refuses the marked source. A same-sector uniform control admits the signal slot but prints chance tags independent of the launch. With coherent exchange added, the two-basis score has a lower bound above 1.99440 at every distance. An exchange followed by a classical code that advances one name per hop also restores the ordinary name at the third station. Its complementary success there is about one third. The moving-frame score tests preservation, and separate fixed-frame banks record the changing tag fractions. For an ordinary first-tag launch the routed first receiver reads approximately (0.002, 0.165, 0.833), and the third reads (0.239, 0.403, 0.358).

A supplied pulse converts half the accepted stock to a charged slot while a common reference prints the compensating sign. Complex-conjugate inputs use the reversed sign standard. All eight final categories are retained. **Both the source-blind uniform host and the routed signal give about 50% signed daughters.** Changing the input tag changes the probability of a particular correctly signed daughter by at least 27.62 percentage points on the route, compared with a maximum upper bound of 0.670 points on the uniform host. The native opposite-sector arms and blank refuse every start. The unpowered converter produces no daughters on any input. A transported flavour name would need an independently identified electron, muon or tau daughter at a physical weak vertex. [Calibrated charged-current apparatus](../../assignments/leptons/README.md) · [Finite common-donor coherence condition](../../../../../Lean/SourceLaw/NeutralSpinTransfer.lean)

The measured phases are per repeated local word. The experiment varies distance but has no independent momentum or energy variation that turns those phases into a mass-squared splitting. A common phase on a committed Kraus branch also cancels from every history probability. The separately imposed \(L/E\) plate and clocked dispersion apparatus have their own splitting and absolute-mass calibrations. [Phase-invisibility theorem](../../../../candidate_laws/mamenas_visser/openwave/row_02/BranchPhase.lean) · [Neutral mass calibration](../../neutrinos/mass/README.md)

Each conditional setting has \(2^{20}\) simulated starts. Hoeffding intervals cover 4,338 primary detector bounds across both labs at 99% or better, using an allowance of 65,536. The per-probability radius is 0.002796, rounded up. Probabilities from successive training matrices carry the column-sum bound at each multiplication. Independent signed spin-mean errors propagate through the orthogonal rotation fit. The two-basis witness also holds conditional on any particular independently fitted unitary decoder.

From the RER root run

~~~sh
.venv/bin/python -B -m model.experiments.mamenas_visser_family_measurements.family_hypotheses.neutrinos --check
.venv/bin/python -B -m pytest -q model/experiments/mamenas_visser_family_measurements/family_hypotheses/neutrinos
~~~

