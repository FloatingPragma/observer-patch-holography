# Does the scalar radius create a distinct travelling excitation?

Two preparations of the scalar triangle give different quartic readings, **27/32 and zero**. After rejecting the prepared vacuum, each emits the same material excitation with probability **1/10 per original launch**. It reaches a second station during free flight. Its arrival establishes transport of an ordinary load on this preparation. A Higgs assignment requires a radial resonance distinguishable through its production and decay channels. [Scalar apparatus](../../../interval_echo_gauge/scalar_grammar/shell_line/README.md) · [Release records](results.json) · [Measured Higgs channels](https://pdg.lbl.gov/2026/listings/rpp2026-list-higgs-boson.pdf)

## Can one frame carry the measured quartic energy?

The sender prepares the lower scalar component at real amplitude \(r\), with one load distributed as \((0,r,1)/\sqrt{1+r^2}\) across the upper, lower and reference addresses. Any fixed Hermitian energy meter on one copy has mean \((a+br+cr^2)/(1+r^2)\). If spectators are prepared independently in a fixed condition for every radius, taking their expectation first gives the same formula.

For the four existing preparations \(r=(0,1/2,1,3/2)\), weight the four means by \((-4,15,-24,13)/13\). These weights annihilate each of the three numerator monomials divided by \(1+r^2\). They also sum to zero. For the two-copy quartic \(V=3(r^2-1)^2/2\), the same combination is exactly \(297/104\). Reconstructing it from the four original joint count banks and their reference coincidences gives **2.87591**, with a simultaneous 99% interval of **[2.37186, 3.41353]**. A common energy zero and any nonzero scale preserve the obstruction. In the stated quartic units every one-frame mean energy misses at least one of the four ideal readings by at least \(297/448\). The two-copy reference quotient measures its specified quartic throughout this test. [Original counts](../../../interval_echo_gauge/scalar_grammar/shell_line/results.json) · [Finite calculation](measure.py)

## Which excitation leaves the source?

Keep the same three addresses and choose a lower component \(z\). For the radial preparation take \(z=1/2\). For the phase control take \(z=(4+3i)/5\), of unit radius. The shell reference has \(z=1\). Interfere the lower and reference ports, read the difference port using the two ternary standards, and undo the analyzer. For these three sources the probability to pass is

\[
 \frac{|z-1|^2}{2(1+|z|^2)}.
\]

The radial and phase preparations pass with probability 1/10 and the shell reference with zero. Every pass releases the normalized difference of the same two ports, up to a global phase. Every subsequent source-independent evolution and detector on the accepted material gives identical conditional probabilities. Their equal acceptance also gives identical joint probabilities for acceptance and downstream readings per original launch. Refusals in both arms leave the shell orbital with probability 9/10.

Opening the three blank contacts of the isolated triangle gives energy 16 on the uniform orbital and 17.5 on its orthogonal complement, in exchange units with the private contacts parked. A native rotation followed by a port read resolves these two lines. Both displaced sources give spectral weights 3/5 and 2/5. The reference has weights 2/3 and 1/3 and returns to its preparation with probability 1/9 at wait \(2\pi/3\). The chosen minimum of the quartic therefore evolves on the isolated triangle.

## Can the receiver distinguish the original preparations?

Yes. Before the vacuum read, a lower/reference contact rotation of \(5\pi/4\), with its private phase corrections, allows a blinded receiver to name the preparation correctly with probability **0.712132**. Give each preparation equal prior weight and one launch per guess. On the lower and reference ports the difference of the two input density operators is \(3(Y-Z)/10\), with \(Y,Z\) the Pauli matrices in that order. A two-outcome read with radial effect \(F\) succeeds with probability \([1+\operatorname{tr}(F(\rho_r-\rho_p))]/2\). The largest value uses the positive eigenspace of the difference, which is precisely the rotated lower-port detector. Its eigenvalue is \(3\sqrt2/10\).

In two banks of 4,194,304 starts each the receiver was correct **71.2075%** of the time. Publishing the vacuum read before the same analyzer gave **50.0008%**. Both the pass and refusal are included. Even retaining the classical gate outcome and measuring the outgoing frame optimally gives chance accuracy in that arm, because both weighted outgoing material preparations agree branch by branch. The two balanced accuracies have simultaneous 99% intervals of [71.1477%, 71.2673%] and [49.9410%, 50.0606%], rounded outwards. These comparisons distinguish two specified source pulses. [Full port counts and pulse calculation](source_read.json)

## Free flight to a second station

Source owner 0 and receiver owner 13 retain their original triangle and read standards. During flight, the contacts incident on the four ternary standards are parked. All other physical contacts and the original degree corrections evolve with the native law. This leaves 236 mobile addresses on the twenty-cell board. An independent matrix exponential checks the spectral propagation at waits 0, 16 and 64. No routing pulses move the launched load during flight.

At wait 64 the three remote ports together give a calculated acceptance of **0.00100253 conditional on passing the source filter**, or **0.000100253 per original start**, for either displaced source. The radial bank records **414** such coincidences in 4,194,304 starts and the phase bank **421**. Halving the exchange strength only during flight gives two coincidences on each source. Suppressing exchange between cells gives zero, as does the original shell source. The 27 banks include source refusals and empty receivers. Their simultaneous 99% binomial intervals include probability-grid rounding. [Receiver counts and intervals](results.json)

Turning the source analyzer to reject \(z=(4+3i)/5\) gives a different launch. Its acceptance probabilities are 9/50 for the radial source, zero for that phase, and 1/10 for the unperturbed shell. The same free flight gave **573, 0 and 282** remote hits respectively at wait 64, in 4,194,304 starts per preparation. The three 99% simultaneous intervals on remote rates per million starts are [120.46, 154.23], [0, 1.53] and [56.08, 79.86]. A local or downstream one-copy detector with a positive click effect that is exactly dark on both unit-radius controls must be dark on the radial preparation too. The two controls span its lower/reference space. This experiment distinguishes a radial pulse from one specified phase using a detector that also responds to the original shell. [Source and remote records](source_read.json)

Finite control limits give a bound for any such detector. In the expansion of the normalized radial input in the shell and phase inputs, the coefficients have magnitudes \(3/\sqrt5\) and 1. Applying the positive square root of the click effect and the triangle inequality gives \(p_{\rm radial}\leq(3\sqrt{p_{\rm shell}/5}+\sqrt{p_{\rm phase}})^2\). The phase-rejecting gate attains equality when its phase click probability is zero.

To distinguish a Higgs candidate, observers would need a stationary electroweak background, a source coupled to its radius, and a common neutral spin-zero resonance in independently calibrated production and decay channels. A many-body scalar realization has a different energy domain from the one-load chart tested here. [Particle criterion](../../../../evaluation/EVIDENCE.md#sm-h)

From the research repository root, replay the source pulses, raw-data calculation and receiver banks with

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.experiments.interval_echo_defect_catalogue.particle_search.higgs.measure
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.experiments.interval_echo_defect_catalogue.particle_search.higgs.source_read
```
