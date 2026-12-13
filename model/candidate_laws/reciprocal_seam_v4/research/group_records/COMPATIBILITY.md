# Can one exchange preserve every comparison?

**Keep the registered v4 exchange for this test.** Suppressing exchanges between occupied colour and weak neighbours protects [some group assignments](README.md) but erases an existing electric signal. The unchanged exchange gives a new, testable prediction. Three local colour readings can distinguish coherent changes of pairing from random changes even when all fifteen pair tests agree.

[Rule](../../SPEC.md) · [Comparison code](compatibility.py) · [Predictions](compatibility.json) · [Independent checks](test_compatibility.py) · [Local phase test](phase.py) · [Sign frequencies](phase.json) · [Independent colour calculation](test_phase.py)

## What changes for the same observers?

Use the [same two charts and manifests](README.md#the-same-tags-in-motion). The restriction changes only free exchange on an occupied colour–weak edge. The electric diagonal, strict opening, gateway order, vacancy moves and booked probes stay fixed. Calculations use the registered tree implementation with the prohibited swap replaced by the identity on **both** members of its orbit. The extra disconnected basis entries have zero probability. No new counters enter the rule.

| Terminal comparison | Registered v4 | Restricted exchange |
|---|---:|---:|
| 12 sees the colour tag after three counts from 0 | 1/4 | 1/4 |
| 12 sees the lower in the corresponding charged experiment | .249880716 | 0 |
| 16 sees the lower after two counts opposite a colour, initial link −2 | 1 | 0 |
| Same with initial link −1 | .997778109 | 0 |
| Mean field work gained after one count at −1 | .222116192 | 0 |
| 16 sees the lower after two counts opposite a vacancy, initial link −1 | .999687318 | .999687318 |
| Same with initial link 0 | .997188556 | .997188556 |

The [occupied bridge](../../SPEC.md#three-terminal-comparisons) is the original feedback experiment. The vacancy comparison uses an adjusted fixed exterior. Its remaining contrast isolates the loss to the occupied move. The result checks every ordered label pair at each integer reading from −2 through +2. On the colour range path the generators themselves agree on every layer. This preserves the [scoped row 04 proof](../../openwave/row_04/SCOPE.md) at every wait, including the phase comparisons.

## A lower bound if both earlier probes are retained

Use the [first matching](README.md#does-retaining-the-row-04-motion-force-a-loss-elsewhere) and its hypotheses. Also assume the same transfer for every colour opposite a lower at the same signed link, independent of spectators, with reversed endpoints reversing the link sign. Ask for **one weak member in each of the first two triples and both original colour pairs odd**. This asks less than identifying the entire preparation.

The two-colour crossing already costs 2/9. On the disjoint mixed inputs, moving the weak member changes the two weak counts to zero and two in some order. The crossed word has only one possible predecessor with the required counts on this contact. The disjoint visit at seven cannot undo this failure. Thus the one-count readings of the occupied bridge at −1 and −2, called p₁ and p₂, give an additional contribution without any choice of exchange phase.

* A lower at rank three and a colour at four give the first triple charge −1. Use p₁.
* A colour at three and a lower at four with first triple charge +2 give the reversed −2 experiment. Use p₂.
* Other mixed inputs can only increase the failure probability. Each weight below is a sum of squared integer coefficients of the [signed preparation](../tie_code/study.py).

| Preparation | Minimum failure | Bound from v4 probes | Actual v4 | Restricted | Held boundary |
|---|---|---:|---:|---:|---:|
| N | 2/9 + (1440 p₁ + 288 p₂)/7776 | .333289 | .444312 | 2/9 | 0 |
| P | 2/9 + (288 p₁ + 1152 p₂)/7776 | .314806 | .444416 | 2/9 | 0 |

Here p₁ = .499761431… and p₂ = 1/2. The last two controls abandon the occupied feedback calibration. A direct evolution of the complete signed ten, including the visit at seven, gives the reported probabilities. A separate two-level formula sums the losses on all mixed contacts. These are model predictions. For uncertain bridge frequencies use lower confidence limits in the nonnegative terms, with the colour bound also recomputed from the measured range frequencies. The bounds concern this instrument and this input only.

## A comparison that sees the coherence

On **registered v4** stop after the first matching. Compare occupied locations and whether each holder has a colour or a weak member. Keep the colour names unread. Score zero unless ranks three and four both have colours. This event has probability 4/9 for both N and P. Its type cannot be entered from another type by that contact. In order along the path, these are colour ranks two and three. The visit at seven acts within the last triple. It can move its weak member or give its odd colour pair a common phase. It leaves the first two pairs' colour calculation unchanged.

Let A be the normalized six-colour determinant with pairs (12)(34)(56) in **colour** order. Let B exchange colour ranks two and three in A. The two real tensors are orthogonal. The electric price is common to both. The registered contact gives

    exp(−iπ(I−S)/4) A = exp(−iπ/4) (A + i B)/√2.

The [fifteen possible pair assignments](../../../reciprocal_seam/openwave/row_13/PAIRING.md) all use real odd projectors. Every assignment therefore gives the same frequency as a fair incoherent mixture of A and B. The [integer projections](phase.json) give at most 1/2 for all three pairs odd, even if the observer chooses the best assignment after learning the weak positions. This bound also applies to a colour-blind half exchange with the opposite phase. It does not cover general coherent measurements.

**A single additional local setting distinguishes these alternatives.** Order the six colour holders by the supplied path direction. On the first three use X, Y and Z respectively on colours 1 and 2, in the [row 04 convention](../../openwave/row_04/local.py). Return zero on colour 3. Multiply the signs after comparing records. A common phase convention and the ability to distinguish colour from weak without copying the colour name are instrument assumptions. The sign of Y must be calibrated. This is a prediction for fresh terminal trials, without an intermediate reading or a reverse evolution.

For O = X ⊗ Y ⊗ Z on these three ranks the diagonal averages vanish. Acting on the 48 signed words gives ⟨B|O|A⟩ = 4i/48. Thus the mean on the coherent alternatives is +1/12, or −1/12 with reversed phase. The second moment is 1/6 on either branch and on their mixture. Including **every** trial gives the following frequencies.

| First matching | Product +1 | Product −1 | Zero | Mean |
|---|---:|---:|---:|---:|
| Registered N or P, also restricted | 1/18 | 1/54 | 25/27 | +1/27 |
| Equal mixture of the two pairings | 1/27 | 1/27 | 25/27 | 0 |
| Hold the crossing quiet | 1/27 | 1/27 | 25/27 | 0 |
| Reverse the phase on this crossing | 1/54 | 1/18 | 25/27 | −1/27 |

The [direct calculation](phase.py) sums terminal probabilities on the full ten for both releases and the held control. The [independent check](test_phase.py) applies local matrices to the six colour axes, including the reversed phase and the two separate real inputs. An absolute error below 1/54 on each mean separates +1/27 from zero. This test was chosen after the pairing loss was known. It distinguishes the stated alternatives and would not identify an arbitrary preparation from a single mean.

## Which parts of a common law are established?

* **Gauge response.** For a single and vacancies the two releases coincide exactly. Replaying the [booked gauge service](../../GAUGE.md) after delivery gives ranks 10 and 10 separately and 12 together, with the original probabilities. The five-level code, reference and Lie premises of that test remain in force. This leaves the complete response of an unrestricted many-stock experiment to check.
* **Causal records.** The [protected primary histories](../../SPEC.md#protected-records) and their dependency order are identical because the change acts only after sealing. The [80-owner replay](../../test_records.py) checks agreement across dispatch orders and distinguishes a latest-version control. The added release comparisons use supplied matched counts. A physical clock calibration, dimensional reconstruction and uniqueness of a spacetime embedding do not follow from that order.
* **Field and geometry.** The bridge compares local flux, work and transport. A reconstruction of three-dimensional fields and spacetime on the same released observers still needs the [separate clock, signal and source premises](../../SCORECARD.md#clock-dilation-three-dimensional-fields-signal-timing-and-bound-pair-dynamics).
* **Rows 13 and 14.** A phase can survive a failed pairing test. To establish a composite, a comparison must track collective identity and charge across further contacts and distinguish separation at the same total stock. The price of the nine still needs an independent calibration with the companion accounted for. Neither the phase test nor the restricted assignments supplies that measurement.

These results do not change the registered law or the reference candidate.
