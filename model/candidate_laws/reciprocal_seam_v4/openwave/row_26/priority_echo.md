# A ruler from a tagged return on the moving path

**Observers can predict when a returned colour first reaches home.** On the [wide release](wide_push.md) a confirmed round trip spans five continuing intervals per link, measured between contacts. Recording when the sender becomes ready and when the far station turns the tag around gives a second, additive comparison. Its clock offsets predict [which local readings make a consistent joint record](relay_slice.md).

[Timing and launch bounds](priority_echo.json) · [Calculation](priority_echo.py) · [Independent small-path check](test_priority_echo.py) · [Receipt checks](test_relay_record.py) · [Clock algebra in Lean](EchoClock.lean) · [Coherent phase control](../row_27/priority_phase.md)

## 2a · Mark the outward leg

Use fresh copies of the [200 named holders](../rest_reference/step.json), Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep both the source and lower in flight. Each observer counts all [continuing writes](../../SPEC.md#which-clock-and-which-order) from release, including waits. Each path link acts once in five. These are simulated follow-ups with an isolated path, supplied colour controls, matched copies and sufficient additional records.

At j interchange 1 and 3 just before the forward link acts. No 3 was present. This preserves the electric reading. The probability of a launch is the chance q that j had a 1. Check for 3 at k>j at the earliest allowed visit, keeping this flag. On the same trial read 3 back at j. Keep all attempts, including misses. Use independent copies for the unmarked position test. The pilot is an intervention.

Let \(L=k-j\). Write 1 is the first forward visit. The unique 3 must advance on every earliest link. If consecutive forward visits have a gap δ, the corresponding reverse visits have gap \(5-\delta\). The last forward link repeats five writes later. The first possible home write and the joint probability are
\[
 t=1+5L,\qquad
 P=q\,2^{-2L-\mathbf{1}_{k<199}}.
\]
For an interior far station 3 must stay during its one contact with the next neighbour. At the end it waits. Every forced hop or stay multiplies the squared norm by 1/2, independent of the other letters. With the tag location fixed, the exchange is a bijection on the remaining words with their fluxes. The untested contacts evolve unitarily. The same argument works with the path reversed.

| Send → far holder | L | First far write | First confirmed home write | P/q |
|---|---:|---:|---:|---:|
| 4174 → 4175 | 1 | 1 | 6 | 1/8 |
| 4174 → 4173 | 2 | 2 | 11 | 1/32 |
| 4174 → 2646 | 64 | 148 | 321 | \(2^{-129}\) |
| 4174 → 175 | 199 | 506 | 996 | \(2^{-398}\) |

The calculation traces the earliest itinerary of every one of 19,900 pairs. The independent check sums the word amplitudes for all 64 relative four-link schedules of period five with two background stocks. With no far flag a home hit of probability 1/8 at six can include a component already present at five. The flag identifies the journey. An extra wait per period moves the three-link return to 19.

**Use short segments.** On each neighbouring link in either direction, at launches in sweeps 0 through 44, even the source-blank contribution alone gives \(P>.05459\). It has weight .873459 and chance at least .5 of a 1 at the launching end to numerical precision. The check includes all 199 links, both lower phases and waits. With ideal independent repeats, 148 copies per link suffice for at least 95% probability of seeing a confirmed event on every link in one direction at one setting, by the union bound. The full-length rates are theoretical predictions. No direct long echo is claimed.

## 2b · Which events define travel?

**Contact stamps.** At first forward contact set the sender reading to zero. For a far arrival at T the far return contact is at T+5 and home at 5L. The far stay consumes the entire interval on an adjacent pair. Demanding equal midpoints on affine clocks of identical rate forces equal offsets there. Two links later this would require \(2\delta=5\), impossible for the integer gap. Every consecutive triple fails. On a unit clock at least one of its three midpoint errors is ≥1/6 even allowing arbitrary offsets. With one common period across holders and repeats, nonuniform clocks matching contact times would require half-period spacing between successive contacts. Adjacent flight time after subtracting the full turnaround would still be zero.

**Launch stamps.** There is an operational way to include each holder's time spent carrying the tag. At an interior station i let \(d_i\) be its recorded delay from left contact to next right contact, in 1…4. The reverse delay is \(5-d_i\). At the two ends choose idle appointments giving \(d_0=d_{199}=1\). After at least one sweep, insert the tag immediately after the opposite contact. This changes no probabilities because only local waits separate insertion from the forward service. At the far station flag the first receipt. For the return, timestamp the tag still there just after the opposite contact or corresponding idle appointment. This extra condition is forced on the earliest successful branch. Leave it free to move home.

The forward duration is \(\sum_{i=j}^{k-1}d_i\). After deducting the far wait \(d_k\), the return takes \(\sum_{i=j+1}^k(5-d_i)\). From adjacent readings assign a length \(r_i\) in signal travel units and add offset \(o_i\) to the clock of holder i, taking \(o_0=0\) for this comparison.
\[
 r_i=(5+d_i-d_{i+1})/2,\qquad
 o_{i+1}-o_i=(5-d_i-d_{i+1})/2.
\]
Both directed durations then equal \(r_i\) in the adjusted stamps. Every length lies between one and four. Summing gives the same range in either direction, \((5L+d_j-d_k)/2\). The [finite calculation](EchoClock.lean) proves additivity. All 19,701 longer pairs agree with the adjacent prediction on the registered calendar, including the reversed sends. The 4174–2646 comparison takes 148 and 169 counts, giving 158.5 with an offset difference of 10.5. Its normalized length is **317/995**. The elapsed contact convention gives **320/995**.

**Test the wait.** On the plus launch at 22 cells, 2678 last acts at write 2. Insert 3 there after write 2, 3, 4 or 5. The insertion commutes with all three idle turns at that holder. At 2687 the first outward flag is at 7 and the required stay at 8. Home first sees the confirmed return at 16. The calculated joint rate is .03073674417 on all four trials of the protocol. Yet half the round trip after deducting the one-write far hold is 6.5, 6, 5.5 or 5. Only the first setting starts as soon as the sender is available.

**What remains supplied.** This ruler includes waiting for service. One can instead count one write per link and report all pre-service waits as processing time. The [alternative continuous rulers](moving_ruler.md) and [clock resolution calculation](phase_budget.md) concern the contact bins only. Neither timing convention establishes a proper light speed. The [phase at a fixed first return](../row_27/priority_phase.md) changes with the pulse. The clocks still require an independent comparison before converting that phase to duration.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.priority_echo` from the repository root.
