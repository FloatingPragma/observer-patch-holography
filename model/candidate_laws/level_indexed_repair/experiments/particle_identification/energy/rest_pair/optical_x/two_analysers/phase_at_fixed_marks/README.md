# Two bits carried by one paid optical arrival

On the two original flights from 1940, X (32676889) received the same single ABCD ticket from 32676894 in all sixteen illuminated settings. The ticket paid for the same job. X could still identify which of four histories had occurred by reading a dated page delivered with the payment. Filling two slots at an intervening station before the flight made X’s complete local reading identical for all four histories. The first monitor upstream still distinguished all four. [Bilateral records](books.json.gz) · [Independent reader](read.py) · [Reconstruction from the paid tickets alone](reconstruct.py) · [Original optical preparations](../README.md)

### What the two receivers measured (2a, 2b)

Send A from 1940. Admit B then C, or C then B, using named donors on the route. Put the third mark at an earlier or a later contact. By the time the flight reaches the first monitor (32677819) the marks are ABC in every history. The monitor retains a receipt signed by 32673408 or 32677859 on that author’s first receipt. The page identifies which pair travelled before the third mark joined it. Farther along the route, station 32677537 has already received a separate ABC payment through another inlet. Finally a fixed donor adds D. At X one more grant can buy a payment to L (32676876). L begins with an empty page register and receives the same signatures as X through that one actual contact.

| Earlier pair pages at 32677537 | Histories distinguishable at X and L | Best identification for four equally likely inputs | Information about the inputs |
|---|---:|---:|---:|
| Neither AB nor AC | 4 | 1 | 2 bits |
| AB only | 3 | 3/4 | 1½ bits |
| AC only | 3 | 3/4 | 1½ bits |
| Both | 1 | 1/4 | 0 bits |

A third observer, Z (32670748), can recover these same distinctions using only the order of four incoming payments. A supplied instrument at U chooses the reporting order from U's own pages. [Observer report and shutter control](report/README.md)

The figures follow from counting equal local records. In either middle setting one pair of inputs gives identical observations and each of the other two gives a unique observation. Each new pair has a place for its first signature. On receipt, the native rule fills empty slots from the payer. It keeps an earlier signature if the slot is occupied. The station's first and second receipts verify this explanation on the very flight reaching X. Removing the source payment at the trigger leaves the reference donor working and X dark. [Reference rule](../../../../../../../RULE.md) · [Preparation and controls](PLAN.md)

The empty reference can be prepared with all three marks on one donor. A held comparison instead sends three independently marked leaves and one blank, joining B and C first. That writes an unrelated BC receipt while leaving both slots of interest free. The four source histories are again distinguishable on this preparation. [Singleton donor records](singleton.json.gz)

### What the independent clock and work calibrations resolve

On a restored copy of each of the original sixteen shots, L ran a separately funded ten-turn clock. X received the science payment between its sixth and seventh clock receipts on both routes. Holding the payment for one motor turn shifted the reading to between seven and eight. Parking it left ten clock receipts and no science payment. The timing comparison leaves sub-tick differences open. On all forty illuminated unclocked exposures, even the marked words at all six stages of the restored work bill agree byte for byte. The four outlet standards give −3 at X relative to a vacant X. The same original route has 5,167 or 5,169 contacts depending on circulation. [Clock receipts](clock/README.md) · [Signed standards](../charge.py) · [Work calibration](../../README.md)

These readings identify two classical bits about the preparation. They can travel with one deposited unit at fixed detector polarity, work and measured arrival bin. If a four-message experiment uses a single unassisted quantum system with a receiver initially independent of the source, a fixed measurement on a system of dimension $d$ guesses correctly with probability at most $d/4$. This follows from $\rho_i\le I$ and the sum of the four response operators being at most $I$. The first setting succeeds on every input. Restricting the entire communication to a polarization qubit would miss the dated information. A photon with other degrees of freedom, or a mode coupled to a guide with memory, is compatible with this comparison. It supplies no measurement of coherent relative phase or free invariant mass.

The two collars give the same science, reference and onward books. For the unclocked experiment the added contacts, their physical collectors and inlet orders transfer on every matched level 12 through 202 by the [original flight refinement proof](../../incident_burst/LEVELS.md) and the [additional chart checks](read.py). The preparation fixes the other exterior stations quiet. This is an experiment available to the specified observers on those spheres. Its occurrence in a settled, unprepared universe is a separate question.

Run `python3 -IBS read.py` to replay the record inference, and `python3 -IB acquire.py` to regenerate both collars with the native service.
