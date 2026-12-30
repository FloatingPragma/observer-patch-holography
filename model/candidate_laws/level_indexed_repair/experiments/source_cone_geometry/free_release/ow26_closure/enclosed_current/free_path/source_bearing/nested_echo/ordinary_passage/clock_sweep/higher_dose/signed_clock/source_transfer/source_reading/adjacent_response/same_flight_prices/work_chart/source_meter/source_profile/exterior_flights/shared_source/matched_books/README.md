# The same local books can give a different chance of a first receipt

Observer 67 received a new grant before any funding home on **two of eight** preparations in panel A and **one of eight** in panel B. Both panels gave observer 27 the same distribution of complete preparation journals. The distributions at 18, 44, 67 and 108 also matched individually. So did each donor’s funding, the total funding histogram, and the distribution of an earlier probe’s entire flight from 52. All sixteen new journeys agreed with the [registered predictions](https://github.com/FloatingPragma/observer-patch-holography/commit/e0e07c3b65) in both service orders. [Signed books](books.json.gz)

| Panel and purchases at 5, 12, 25 | First receipt at 67 | What 67 did next |
|---|---|---|
| A, (2,2,0) | Credit 52, from 44 | Returned the grant to 44 |
| A, (4,4,0) | Credit 56, from 44 | Paid observer 42 |
| B, (3,1,0) | Credit 52, from 44 | Returned the grant to 44 |

On all three successes, 27 paid 44 and 44 paid 67. The two senders could predict the outcome by counting their preparation issues modulo three. On these sixteen preparations, success required remainder 2 at 27 together with remainder 1 at 44, and every preparation with that pair succeeded. Each sender saw the same distribution of its own remainders in both panels. Combining their observations gave different frequencies for that particular pair. In each panel two grants came to rest before reaching *any* of the watched homes. Every exposure was included.

**What comparing records adds.** Every sum of separate functions of the matched readings has the same mean in the two panels. It therefore cannot reproduce both measured first-passage frequencies. The entropy of the pair of remainders was higher in A by exactly ln(27/4)/8 nats. This is a descriptive consequence of the chosen equal exposures and the measured joint counts. The probe responds to the two transfers that deliver the grant. A separate control shows why the choice of readings matters. Donor 12’s complete preparation journal, combined with the independently forecast lookup table, classified all sixteen journeys correctly. The emitter and receiver tests concern finite local records. Coupling their entropy difference to an area at fixed volume or to radial acceleration remains open. [Preparation and matched controls](PLAN.md) · [Earlier entropy test](../README.md)

Run `python3 -IBS forecast.py` and `python3 -IBS read.py` here. In the reference simulator environment, `python -IB acquire.py` reproduces the signed archive in both service orders.
