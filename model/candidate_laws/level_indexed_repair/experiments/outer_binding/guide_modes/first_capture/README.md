# How long can the freely released grant survive?

On the bounded Level 202 guide, register 3 releases a surplus through a line with two returners six stations from the center. Register 2234 catches the **35th transfer**. All matching payers and receivers retain a record. Turning only register 3’s launch door sends the same surplus to register 10 on the **first transfer**. The 35-transfer path is the longest possible on this mounting at this spacing, across all 31 launch sites and every opening of every working door. [Native tickets](tickets.json)

### 1, 2a and 2b · First capture after release

Start from the [measured guide](../README.md). Each of the 31 line stations and each enrolled returner holds one resident unit. Add one unit at a line station and freely clear the repair. A payer needs two units. Its payment leaves it with one and makes its working neighbour the only possible next payer. When a vacant neighbour receives the unit, all holdings are at most one and this trial is over. Its permanent receipt and the matched earlier issues establish the flight length. The number counts transfers in the agreed causal history. Each participant dates its part by its own issues and receipts.

| Returner spacing | Complete Level 3 maximum | Earlier measured maximum | Bounded Level 202 maximum | Earlier measured maximum |
| --- | ---: | ---: | ---: | ---: |
| No returners | 33 | 8 | 33 | 8 |
| ±3 | 35 | 18 | 37 | 19 |
| ±4 | 37 | 19 | 37 | 16 |
| ±6 | 37 | 17 | 35 | 18 |

The first payment from each newly reached site can choose any of its three doors. Every later payment there must use its cyclic successor. Following these three choices exactly once per newly reached site enumerates every distinct first-capture word on the fixed contact chart. Every word is realizable by assigning the first recorded door at its payer before launch. Every working site has a path of at most two contacts to a vacant catcher. An infinite flight would revisit some station infinitely often, send infinitely often to each neighbour in turn and hence reach a vacant catcher. This proves that every branch terminates. Idle delays between payments can change waiting times while preserving the word.

At ±6 on Level 202 there are 4,753 distinct possible words. The [reader](read.py) checks all eight maximum-length preparations and their one-door controls against fresh, bilateral native records. It also checks 65,706 earlier launches on each mounting. The [original archive](../level202.json.gz) alone sampled paths of at most 18 transfers at ±6.

**OW-31 remains Partial.** Moving the returners from ±3 to ±6 produces a second spatial mode with a cost below one grant per full turn. Yet every single freely released surplus on those openings reaches a vacant catcher. The extra static mode therefore supplies no continuing free oscillation of this surplus. Stationary bound preparations could still respond to a probe at particular energies. The missing measurement is a transition of the same ordinary preparation whose independently measured work puts it below escape. One red calibration predicts a second hydrogen frequency at 27/20 times red for the 2-to-4 versus 2-to-3 transitions. The prediction needs independent clocked detections and a spatial-mode comparison on that preparation. The [mounted chamber](../../../energy_closure/work_spectrum/separation/README.md) already permits this kind of work and optical comparison with a supplied binding operator. The [finite Stone theorem](../../../../../../../Lean/Dynamics/StoneConverse.lean) assumes continuous reversible evolution of the measured observable algebra. A table of spatial work prices alone leaves that hypothesis open.

Run `python3 -IBS read.py` for the exhaustive check using the standard library. Run `python3 -IB acquire.py` to regenerate the sixteen fresh receipt books with the native engine and NumPy.
