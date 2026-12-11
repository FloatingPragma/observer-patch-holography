# What the original receivers recorded

The two owners of the strict birth end with one stock each. On the matched electric preparation, owner 1557806150 changes from zero to −3 charge thirds and owner 1557806151 from −3 to zero. Their outward changes on the shared seam are −3 and +3. Neither source row has a terminal clock acquisition. These numbers are native address **offsets**. The public API takes the sum of an offset and the run's full decimal address base. [Run and address base](../../../../runs/level202-r7904/level202-central.json)

The six booked receivers in flight order have settled charges of 0, −3, 0, +1, +1 and +1 thirds. These are also their initial charges. Each recorded zero primary transfer on its two rim links. Five receivers finish with one stock and one with a vacancy. The negative stock at 1557806192 belongs to that owner's preparation. Its terminal request was declined. A detector at 1557806192 that sees only the settled load and charge cannot distinguish this stock from a later delivery of a lower. [Original cut-2 records](receipts.jsonl)

Two acquired senders have independent receiving copies. The table gives sender-first readings. Charge and flux are in thirds of the elementary charge. The local exposures are the two booked pulse counts in units of π/6. The electric experiment is a matched sharp preparation. The sign bits compare the sender's raw and corrected joint reading with its copy at the receiver.

| Sender → receiver | Local exposures | Settled charges | Settled loads | Outward changes on exchange | After return | Sign bits at both ends |
|---|---|---|---|---|---|---|
| 1557806856 → 1557806859 | 97, 181 | +1, −3 | 1, 2 | −4, +4 | 0, 0 | 1, 0 |
| 1557806887 → 1557806884 | 98, 182 | +1, +1 | 1, 1 | 0, 0 | 0, 0 | 0, 0 |

At each sender the settled charge of the peer minus its own predicts the exchange increment above the primary reading. The return restores that reading at both ends. The load detector distinguishes the negative double of the first comparison from the negative single produced at the birth. Their electric charges alone agree. Only 1557806856 among the six track receivers recorded a terminal clock, and its registered route goes to the double outside the track. Neither comparison times the flight of the source-born stock. [Original cut-2 records](receipts.jsonl)

The reader verifies the `20261203-electric-seams-v1/level202-r7904` manifest (SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`), its address-base receipt and the ten API responses. The raw response bodies in query order, each followed by one LF, have SHA-256 `c80d9ec92c4e657ee8752350096a06a4112456f6d8b08d70f6d9ca743ff4d298`. The birth offsets come from the enrolled source, the six flight offsets from its second face, and the two comparison peers from the booked terminal routes. The reader pairs them by full native address and reciprocal slot. It reads no elapsed time from a dependency rank. [Manifest](../../../../runs/level202-r7904/manifest.json) · [API and electric-cohort definitions](../../../../cloud/reader.md)

From the OPH root, run `python -m model.candidate_laws.reciprocal_seam.openwave.row_02.archived_charge_balance.archive_pan.read`. Append `--live` to reacquire the frozen responses from the public service. The offline checks exercise a wrong formation, wrong receiving slot, mismatched sign copy, corrupted reciprocal flux, failed return, duplicated owner and missing clock.
