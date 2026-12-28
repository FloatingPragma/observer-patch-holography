# How local must a recoil measurement be to constrain mass?

Observer 1841 sees the same two arrivals in a joint and a serial release after the arrival order has been matched. Under a momentum balance, the guides' response during the flight matters for interpreting those arrivals. The [original six-donor comparison](../README.md) allowed each station a reaction determined by its own book. The equality of the six inferred mass coefficients still follows if each **pair of adjacent stations** can contribute an arbitrary joint reaction. Two forks separated by **two contacts** already have enough recorded information to accommodate unequal masses. This distinction holds on the two prepared guides at Level 202.

## 2a · What the observers can compare

On each guide, compare every joint release to the serial release with exactly the same complete book at 1841 through its second receipt. There are 24 such comparisons. In each, only the later-funded inlet's fork has a different book. Its three neighbours have identical books in the matched pair. More strongly, all comparisons changing that fork give exactly the same before-and-after tuple of **all four** books, across donors, partners and guide lengths. The altered length of the distant lead leaves their local preparations fixed. [Bilateral flight records](../books.json.gz) · [Aperture calibration](../aperture.json) · [Comparison of every tuple](check.py)

Suppose each station and each physical bond makes an additive contribution to the reaction. Allow each contribution to depend arbitrarily on its endpoints' complete compact histories through capture and their fixed local preparation. In a matched comparison only the changed fork and bonds incident to that fork can contribute a difference. Because their book tuples repeat, the sum of these differences is one value per fork. There is no independence assumption about the two ends of a bond. This reestablishes the repeated differences required by the [finite mass-coefficient theorem](../GuideBalance.lean). With additive momentum balance, the incident and outgoing momentum convention of the guide, and at least two distinct terminal proper velocities, it implies that the six donor coefficients are equal. The common scale, proper velocities and actual guide recoil still require independent measurements.

## 2b · A comparison two contacts away

Each fork sets a bit by comparing its own four-entry journal with the one it recorded when its inlet alone released a unit. Three short-guide solo flights give the templates. These bits can be computed at the forks without the other observers' times, a source label or the schedule. Each pair of forks has a common neighbour.

| Inlets | Forks | Common neighbour | Predicted difference when both bits are one |
| --- | --- | ---: | ---: |
| 0, 2 | 2000, 1896 | 1833 | −1 |
| 0, 4 | 2000, 1960 | 2025 | −6 |
| 2, 4 | 1896, 1960 | 1873 | −2 |

To test identifiability, assign inlet masses 1, 2, 4 and one component of terminal proper velocity −1, 0, 1. The product of the mass difference and the reversed velocity difference gives each tabulated impulse. A pair contributes that impulse exactly when both of its fork bits are one. In a joint release only the two funded forks match their solo books. In a serial release the later fork sees a different order. Scoring against the donors and terminal arrivals reconstructed from both ends of every ticket gives the tabulated difference on **all 24 joint releases** and zero on **48 serial releases, 12 singles and two blanks**. The long-guide records were kept out of the bit calibration. Both guide lengths and both donors at each inlet use the same rule.

## Can a fork know both answers during the flight?

Yes, on a changed guide with three tagged inlet gates. Each fork can tell whether its first payer was its own inlet. On this menu that one comparison reproduces its solo-template bit. The gates send different native provenance bits with their ordinary payments. A payment from the common neighbour brings the upstream information to the downstream fork. There the observer combines the incoming bit with its own first payer. All 72 two-donor releases deliver this comparison before 1841's second receipt, by causal chains of matched tickets. In 16 of the 24 joint releases it also precedes 1841's first receipt. In the other eight the records leave those two events unordered. [Marked native records](relay-books.json.gz) · [Local readings and their ordering](relay-readings.json)

For example, after releasing 2027 and 1835 together, observer 1896 first receives from gate 1903. On its second credit, neighbour 1833 delivers gate 2007's bit. Funding 1835 first preserves both payers and clock dates but changes the second payload to gate 1903's bit. Removing the tags from the books gives exactly the original records in all 86 settings, for each of three tag placements. On each marked placement the calibrated reader gives all 258 pair answers correctly. Permuting the gate tags while keeping the old decoder makes 48 answers wrong. With the gates unmarked the decoder returns no positive pair. [Tagged-guide acquisition](relay_native.py) · [Ticket and causal-order checker](relay.py)

The three impulses in the table are chosen by the unequal-mass account. The timing measurement removes the objection that the downstream fork would have to learn the joint answer after capture. A guide-recoil detector calibrated independently of the donor assignments could decide whether the guide actually exchanges the proposed impulse. The clock, work and terminal readings alone allow both mass accounts. This limits their use for OW-02 and OW-30.

Run `python3 -IBS check.py` here for the 24 matched comparisons, `python3 -IB relay_native.py` for the native tag controls and `python3 -IBS relay.py` to read their paired tickets. [Book comparison](check.py)
