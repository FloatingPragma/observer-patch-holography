# Can the recorded signs distinguish all twelve responses?

**2a · Yes locally within the calibrated response model.** Consider the same small change of the hand transformation after four quiet writes, expressed in the twelve OPH port strengths. The probabilities of the subsequent signs have **twelve independent derivatives** on the delivered Level 2 histories. The actual signs also prefer the unaltered law to erasing the phase of any one port. A detector applied immediately before the final measurement has only seven independent derivatives.

[Reader](response.py) · [All strengths, controls and counts](response.json) · [Independent calculation](test_response.py) · [Gauge hypotheses](GAUGE.md) · [What travels](TRANSPORT.md)

## Which signs carry the information?

From the [eight unlaunched settlements](manifest.json) reconstruct every delivered hand path at homes 0 and 79 or 319. Start at opening or reset. Retain paths lasting at least five active writes. The first four are quiet because moving a unit triggers a read. There are exactly twelve ordered, signed comparator differences before the cut. The remaining word moves and reads the hand. All selection uses appointments, contrasts and the trigger mask. Signs enter the score last. This is an exploratory analysis of existing archives.

Keep the prescribed three local ports, their two block representations, the central phase of 30° per active write, precision 1/3, reset and sign tests. Use no position averages, rates, energies or clock in seconds. Let x be the reset ray acted on by the first twelve turns. Pull the actual final analyser back through all remaining turns to get y. The central phase commutes through the moves. Both rays are calculated predictions from the measured word. Neither ray is read from the simulator.

For settings a in the [given port convention](../chime/ports.py) put

    M(a) = exp(i Σₚ aₚ Hₚ)
    pᵢ(a) = | yᵢ† M(a) xᵢ |²
    Jᵢₚ = 2 Re[conj(yᵢ† xᵢ) i yᵢ† Hₚ xᵢ].

The native case is a=0. The proposed change is common to all selected paths at that cut. It parameterizes a possible systematic change of the response. No such extra pulse was delivered in these runs. The [four-write derivative](ALGEBRA.md) also has full rank at every one of the selected L2 prefixes numerically, with smallest singular value over all of them 8.58×10⁻⁷ in the complex matrix norm. Thus these are locally supported variations of each word, sometimes poorly conditioned. Small enough changes preserve the signs of all nonzero comparator differences. Opposite ends share an angle. The separate subset greedily retains only paths sharing no absolute angle, shortest paths first, so local changes need no conflicting settings on that subset. All these tests concern the support of random histories. Deliberate control of a selected setting is a separate experimental capability.

## How much does the detector distinguish?

Divide each row of J by √(pᵢ(1−pᵢ)). Full column rank makes a local inverse on some twelve output probabilities by the inverse function theorem. The singular values measure sensitivity in the given port units. At the last instant both analysers use only one ray in each block. An arbitrary block generator acting with the same eigenvalue on those two rays is invisible. The remaining two-dimensional and one-dimensional complements allow five invisible real directions after the trace constraint. This predicts rank at most seven, as found.

For a sign test, vary just one port by an independent uniform phase per retained path and average it out. If the three contributions to the amplitude from Pₚ, Qₚ and their complement are A, B, C, the rival predicts |A|²+|B|²+|C|². This removes coherence between the three sectors. Test all twelve specified rivals. Also compare changes of size ±1 along each of the twelve right singular vectors chosen from the design without outcomes. These are comparisons of sign distributions, conditional on the measured contrasts, routes and load stop. The rate readings downstream are excluded. Positive log score differences in nats favour the original law.

| Paths | Signs | Rank at cut / last | Smallest singular value | Least advantage over 12 phase erasures | Least advantage over 24 shifts |
|---|---:|---:|---:|---:|---:|
| L1 | 177 | 12 / 7 | 1.60 | 2.88 | −3.48 |
| L2 | 4,187 | 12 / 7 | 9.11 | 230.38 | 33.95 |
| L2 excluding longest run | 1,477 | 12 / 7 | 5.26 | 78.88 | 7.92 |
| L2 separate paths | 1,537 | 12 / 7 | 5.34 | 82.17 | 4.26 |
| L2 separate excluding longest | 577 | 12 / 7 | 3.10 | 34.20 | −0.34 |
| L2 prefix order 0,1,5 only | 653 | 12 / 7 | 3.70 | 42.14 | 1.42 |

Some smaller panels prefer a changed response. The data include one outcome per path. Rank is a property of the conditional probability model at the actual design points. The likelihood comparisons use the measured signs. Together these show sensitivity to all directions given this calibration. They cannot exclude every lower-dimensional model with side information, recover an arbitrary unknown response from one binary sign, or establish an autonomous gauge field. The [memory bound](HANKEL.md) uses a distinct, exact probability argument.
