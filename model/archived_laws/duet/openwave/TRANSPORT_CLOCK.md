# A phase clock carried by a persistent signed load

**2a · Native readiness readout of transported phase.** A lone double moves from observer 0 to observer 6 in the original Duet law. At its next own question, receiver 6's ready probability is **.32960572 or .32087871** for opposite supplied triplet phases at 0. The receiver can read a phase accumulated on the very hand that carries the signed load, through its usual readiness detector. Across two successive odd transfers the same phase increment follows the carried hand's **\(0.0625\) radians per own ready answer**, irrespective of which of the two earlier homes counted an extra tick.

[Executable](transport_clock.py) · [Receipt](transport_clock.json). From reverse-engineering-reality, reproduce and check with

~~~sh
.venv/bin/python -m model.candidate_laws.duet.openwave.transport_clock
~~~

The comparisons evaluate native detector probabilities using positive histories of the free offer process. No empirical frequencies or timed flights are claimed.

## 1 · Signed preparation and local matching

Prepare one double at 0, all other loads single, every electric label zero and every reserve 19. Its load sign is \(+1\) in the native deviation dictionary. The complementary preparation changes it to one vacancy and leaves every other setting and price unchanged. The sole nonzero signed deviation cannot cancel. Its own hand travels with it on an odd load transfer. The receiving-single work and phase analyzers operate at the opposite endpoint, on the previous single's hand. These two hands have established distinct roles in the native receiving records. This preparation keeps the signed mobile load and the phase-carrying hand together.

Use the declared score basis. Prepare at 0 the four relative phases
\[
(e_0+e_j)/\sqrt2,\quad (e_0-e_j)/\sqrt2,\quad
(e_0+i e_j)/\sqrt2,\quad (e_0-i e_j)/\sqrt2 ,
\]
with \(j=1\) or \(2\). All four share the score distribution. All other homes start in the upper ray \(e_4\), except for the declared change-of-receiver preparation used below. The input coherence is supplied.

Release the ordinary independent offers, including load, face and reserve choices. Retrospectively match a list of local comparison records. Every participating home must have exactly the indicated questions through its last stipulated shared event. Events outside the homes whose listed questions are still to come can be summed out, as in the [matched transport controls](CLOCK_CONTROL.md). They cannot change any active participant's hand, reserve or relevant seam. Their local activity is unrestricted.

- **Direct path 0→6.** At 0 allow zero or more designated prefix questions on its neighbour seam 0–1, with setting 0 and home 1 waiting. Its own recorded answer on each is R (ready) or W (wait). This applies the local filter and performs no load move or port turn. The next stipulated question is 0–6 with the fair setting transferring the signed deviation, both ready.
- **Two-transfer path 0→1→2.** The earlier holder 0 uses the same type of prefix on 0–4. Transfer the signed load to 1 on the axial 0–1 seam. Holder 1 may accrue more waits or ready answers on 1–5 with 5 waiting. Then transfer to 2 on the nonaxial 1–2 seam, both ready.

For each stipulated transfer with the double the lower endpoint gains −1, and with the vacancy it gains +1. The signed setting is correspondingly 0 or 1. Both destination reserves and source reserves support either branch. Each realized transfer into its blank electric seam deposits one unit of squared field price, split equally across the two carried prices. The last receiver's reserve is 18.5 on the direct path and 18 on the two-transfer path. The readout of the phase uses the same work and signed-load ledger. All earlier prefixed holds leave the ledger untouched.

The terminal observation is the receiver's **next local question after arrival**, with both ready and wait retained. The receiver's readiness probability before the next action is the same on every kind of offered comparison. The code checks it on native load, reserve and face settings. All other detector replies at that terminal question can be summed. In the transfer itself the native work and phase outcomes address the now-single former source. With the independent product preparation they cannot change the carried hand's conditional ray at the receiver. The program verifies all nine positive combinations of those two detector replies on the direct preparation, and their marginal readiness at the destination. This justifies summing them in the clock comparison. No terminal projector has been added.

The receipt gives each relevant own tick count, the two participants' load and reserve records, the matched-path probability, and the receiver's joint ready probability per opening. Unmatched histories contribute zero to the latter. The setting probability for the matched list uses each next offer weight divided by the total probability of touching a home with a listed event still to come. This uses the participants' own event records and does not prescribe when the scheduler issues those questions. The waiting time to the receiver's next question is summed out.

## 2a · Sharp references, quadratures and readout

On a ready answer at the current holder, the ratio of the two score amplitudes gains relative phase \(-\beta=-1/16\). The source's actual sharp level-0 and level-\(j\) readiness probabilities supply their rate ratio independently of the phase detector comparison. Its logarithm is .0625. A wait changes the relative magnitudes by a real factor. The axial move 0→1 preserves the two score sectors. It rotates a ray inside the score-1 plane, while leaving the ground axis unchanged. The final nonaxial move mixes those sectors. Its known port effect lets a readiness measurement, which reads the next score distribution, detect the intervening coherence.

Let \(w_0,w_j\) be the probabilities of the matched detector history for the two separate sharp preparations before the terminal question. These keep the same local settings and all unrelated receiving-single answers marginalized. Define their conditional visibility \(v=2\sqrt{w_0w_j}/(w_0+w_j)\). For the four coherent preparations the matched-history probability is \((w_0+w_j)/2\), independent of the phase. The erased control physically corresponds to choosing the two initial sharp rays at random in equal proportions. Its terminal probability is the weighted sharp mean. The program verifies that this also equals the average over either pair of opposite coherent phases.

Write \(p_+,p_-,p_{+i},p_{-i}\) for the native terminal ready probabilities. Form the measured complex contrast
\[
Z=\frac{(p_+-p_-)-i(p_{+i}-p_{-i})}{v}.
\]
For a fixed route and signed setting, its constant factor depends on the final turn and the receiving store. Each counted ready answer of the carried hand multiplies its relative phase by \(e^{-i\beta}\). Refer \(Z\) to the matching route with no added prefix questions. Its ratio to that reference is \(e^{-i\beta N}\), with \(N\) the number of additional ready ticks across the holders.

For example the double with \(j=1\) gives the following actual readiness probabilities at 6:

| Added replies at 0 | \(p_+\) | \(p_-\) | \(p_{+i}\) | \(p_{-i}\) | Recovered phase change |
|---|---|---|---|---|---:|
| none | .32960572 | .32087871 | .32511887 | .32536556 | 0 |
| R | .32987889 | .32116628 | .32567180 | .32537337 | −.0625 |
| RR | .33012979 | .32147394 | .32622186 | .32538187 | −.125 |

At the baseline direct transfer the phase-dependent difference per entire opening is approximately \(5.13\times10^{-5}\). The absolute matched-path probability is .00588031. The same phase tests on \(j=2\) and the complementary vacancy have distinct native readout contrasts and recover the same relative phase increments. One added W alone gives zero normalized phase change, and RW and WR give the same phase increment as R. The calculation uses the sharp readiness ratio and the baseline contrast for its predictions on the later ticks.

The two-transfer path supplies a separate clock comparison:

| Ready ticks during custody at 0 | Ready ticks during custody at 1 | \(p_+\) at 2 | \(p_-\) at 2 | Recovered phase change |
|---:|---:|---:|---:|---:|
| 1 | 1 | .34008556 | .33153754 | 0 |
| 2 | 1 | .34023575 | .33196105 | −.0625 |
| 1 | 2 | .34023575 | .33196105 | −.0625 |

The phase follows the counted ready advances of the hand, including the arrival-producing comparison at each departing holder. The absolute counters of 0 and 1 are separate. Their contributions are joined by the matched odd-transfer record. Moving the extra successful tick from 0 to 1 leaves the measured phase change and the four terminal probabilities at 2 equal in the matched histories. This result also holds for the vacancy. Moving a wait between the two homes changes the raw readiness probabilities by about six parts in a million, because their carried prices differ. The normalized phase change stays fixed. The comparison uses the algebraic sector preservation of the first axial port and the shared carried price, rather than a supplied conversion from scheduler time to elapsed receiver time.

## Erasure and the opposite fair setting

In the direct matched R-prefix control, keep the fair setting on 0–6 that holds the incoming load at 0. The receiver obtains identical ready probabilities .35920110 for all four source phases. Change its own initial ray from \(e_4\) to \(e_0\). Its held-branch probability becomes .30624768, still independent of source phase. On the actual moving branch this change of receiver preparation leaves the four conditional readout probabilities unchanged. This crosses the source reference with the receiver's own memory. It supplies a genuine phase-sensitive transport comparison against both the erased input and the native reversed (holding) setting.

## Scope of the proof

On this finite comparison the carried nonzero deviation can retain coherent phase and its receiver can read that phase after unsteered odd transfers, through readiness alone. The held-out phase changes arise from local ticks on the same carried hand at two homes. This is a positive comparison under [X1 and Q4](../../../candidate_laws/REQUIREMENTS.md). It exercises [E1](../../../candidate_laws/REQUIREMENTS.md) through an independently recorded seam-price increment, while the ready-gap calibration uses the declared hand scores and readiness meter. The experiment does not provide an independent apparatus-cost, recoil or rest-energy comparison as in E2 or P4.

For OW-03 this supplies a transported phase clock and a tick-dependent independent receiver signal on the signed excitation. Its initial coherence and score gap are supplied. It is a conditional clock prediction on matched histories, rather than a demonstrated frequency-rigid beat generated by the unrestricted process. Without an independently measured rest-energy component, there is no calibrated identification of this internal gap with \(mc^2/\hbar\). For OW-30 the same signed load now carries phase through two native exchanges. An independently ranged wavelength, momentum and dispersion relation are still needed. The comparisons distinguish ordinary recipient memory from carried phase, but imply no calibrated proper distance or spatial wave equation.
