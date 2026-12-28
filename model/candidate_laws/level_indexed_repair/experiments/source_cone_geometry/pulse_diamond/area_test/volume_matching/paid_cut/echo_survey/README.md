# How long does a reply take between two cut observers?

Observers 444 and 724 each received a reply **five of their own receipt credits** after starting from their enrolled boundary events. Both source placements gave the same two positive readings. This experiment supplies one reciprocal record comparison on the boundary. It also measures exactly which extra funding the callers used.

| Caller → responder → caller | Request arrives at responder | First returned echo at caller | Elapsed entries / credits |
|---|---|---|---|
| 444 → 724 → 444 | 724 entry 3878, credit 1938 via 813 | 444 entry 4109, credit 2053 via 515 | 11 / 5 |
| 724 → 444 → 724 | 444 entry 4109, credit 2053 via 515 | 724 entry 3885, credit 1941 via 813 | 11 / 5 |

**2a · Clock and funding.** On opening 1501, each caller starts at its previously [enrolled cut receipt](../README.md) (444 at 4098/2048 and 724 at 3874/1936). Separate bits identify the question in each direction and the reply generated on receipt. On the original eleven-plus-ten probe, 724 hears and issues its answer to 444. Neither caller receives a reply before that preparation clears. One further grant at each home makes both exchanges finish. Giving a single grant to 444 alone or to 724 alone completes neither direction on either placement. These two grants are minimal among continuations funded exclusively at these endpoints. [Both reply books and omission trials](records.json) · [Single-grant controls](records-one.json)

**2b · Independent clock checks.** With the same dates and funding, redirect each caller’s question to the neighbor it pays on its first subsequent issue. Require that neighbor to receive directly from the caller and the caller to receive the answer directly from the neighbor. The 444→515→444 exchange costs two of 444's credits, and 724→643→724 costs one of 724's credits. The latter already completes during the original probe. Each responder’s first outgoing echo follows its request receipt by one local entry and zero local credits on both the primary and calibration runs.

The primary five-credit span matches across placements. Normalizing by the direct-neighbor exchange at the respective caller gives 5/2 and 5. A universal distance per native door, or a common physical duration per credit at the two homes, requires an independent premise. This instrument measures an elapsed interval for an identified round trip, including availability of paid service. The longer [three-home survey](triangle/README.md) uses a different funding preparation.

**Verification.** Disabling either responder removes its returned bit and preserves the other caller’s complete reading. The blank and all tagged trials match on the underlying payments at every home. For every issue the reader checks the label against prior incoming receipts and local arming. It matches every arrival to the holder’s paid issue. [Plan](PLAN.md) · [Acquisition](measure.py) · [Independent reader](verify.py)

Run `python3 -I -B measure.py` and `python3 -I -S -B verify.py` here for native replay and cold readback. Run both commands again with `--one-grant` for the two single-endpoint funding controls.
