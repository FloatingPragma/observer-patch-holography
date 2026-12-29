# Predicting what a collector can spend without emptying the bank

Observer **32670721** could already pay for ten jobs when its two neighbours were also made collectors. Seven further releases reached the surrounding apparatus. The neighbours each gained one payable job. The original observer could still pay for precisely ten. This was the last of nine consecutive stages on one Level 202 bank. A prediction from the first 107 grants gave every receiving station’s change in purchasing power over the remaining 80. [Registered programme](PLAN.md) · [Complete bilateral books and job offers](books.json.gz)

### 2a and 2b · One calibration, three new detector settings

The ring has six working sites and one forwarding exterior neighbour. They each begin with one resident. The seven outer collectors also begin with a resident and are held throughout. Admit one grant at a time. Until it reaches a collector exactly one permitted station can pay. Use its ordinary next door. Receipts, stocks and doors persist across every launch. In later stages additional *ring* stations become collectors. Each stays held from then on, including when it could afford additional payments. The mounting, choice of sources and permission to hold a collector are laboratory inputs.

To measure work, give each reporter its own disposable copy of the cut. Let that station pay repeatedly until it first refuses. Its payees confirm every job. The successful count measures its immediately available work relative to its resident. All fourteen stations were tested at all ten stage boundaries. The science bank continues from the original cut. This detector can accumulate work through many releases. In the [vacancy measurement](../README.md), each release instead saved at most one grant on a restored catcher's job.

| Stage | Launches | Ring collectors | Predicted and measured increase in jobs |
| --- | ---: | --- | --- |
| Calibrate the intact ring with six mixtures of sources | 107 | None | All 107 grants held at the exterior collectors |
| Release from 33360896 | 18 | 32670721 | 2 |
| Release from 32674305 | 55 | Also 33358336 | 8, 3 |
| Release from 33360896 | 7 | Also 32676864 | 0, 1, 1 |

The first six mixtures form an invertible six-by-six matrix of admissions. The books show a whole number of turns at each working site per mixture. Solving for the payments per door attributable to each source recovers all 36 entries of the previously measured static response. Source 33360896, for example, gives 23/51 payments per door at itself and 1/17 per door at 32670721. These calibration numbers come from the first 107 grants alone. Applying the competing-catcher equation to this matrix gives the last three rows of the table before their reports are read. Total affordable jobs on the separate held-collector assays at the end equal all 187 grants. Both physical collars have the same tickets, including payer dates, payee dates and absolute transfer ordinals. [Native acquisition](acquire.py) · [Independent reader](read.py)

### Does one source change the work a second probe delivers?

Use the 18 successive launches from 33360896 while 32670721 alone collects inside the ring. At each initial cut, test the pump alone, a second one-grant probe alone and the two together in both orders, on matched copies. The measured interaction is the change in *extra jobs* delivered by the probe when the pump goes first. With 32674305 as the probe source the pump increased its realized work by one in two preparations, decreased it by one in two and left it unchanged in fourteen. Both orders gave the same combined number of jobs. All five probe sources had effects of both signs, with an exact average of zero over the eighteen releases. [Paid pump–probe branches](probes.json.gz)

There is a finite reason. Write \(b_i\) for the extra jobs the probe alone delivers at pump cut \(i\). A single grant stops on its first capture, so \(b_i\) is zero or one. On the pump-then-probe arm, the pump makes exactly the next cut. Subtracting the two single-source work readings leaves \(b_{i+1}-b_i\). Across any consecutive block these differences sum to a value between −1 and +1 job. Across a full recurrence they sum to zero. The proof also applies to longer programmes wherever the same sequential preparation, binary yield and purchasing-power calibration hold. [Finite bound](MixedWork.lean)

The static transfer response is spatially nonuniform on this apparatus. Its measured pump–probe work includes a term sensitive to the retained ready doors, which can change sign on successive preparations. These records give no persistent nonzero interaction term on the complete cycles of this detector. A test of electric potential energy would need an independently identified source, test charge and mechanical work observable on calibrated separations.

Run `python3 -IBS read.py` for the full record check and `python -IB acquire.py` in the simulator environment for the two native reacquisitions. From the repository's Lean directory run `lake env lean /absolute/path/to/MixedWork.lean`.
