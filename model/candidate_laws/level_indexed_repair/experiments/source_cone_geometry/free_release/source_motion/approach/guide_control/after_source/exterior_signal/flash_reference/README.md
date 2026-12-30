# Which door did the source flash use?

Each of three receivers can point to a definite entry in its own notebook: **this is the door through which I heard C**. The receiver then asks a different emitter for a science pulse. Whenever it arrives after the original C flash, the science pulse enters a different door. No distance measurement, synchronization or conversion from ports to angles is needed for this comparison.

| Receiver | Original C flash | Science emitter | Science return after C flashed | Science return when the original drive was absorbed |
|---|---|---|---|---|
| …788053 | From …788054 on port 0 | …788043 and …788046 | Port 1 | Port 0 |
| …788063 | From …788058 on port 1 | …788045 | Port 0 | Port 1 |
| …788054 | From …788051 on port 1 | 8 | Port 0 | Port 1 |
| …788054 | Same registered door | 15 | Stops at 109 | Port 1 |
| …788054 | Same registered door | 97 | Stops at 109 | Stops at 109 |

On occupied-drive preparations, C's isolated grant made the original eight-contact circuit. The reader follows its signed issues and receipts and finds the reference arrival in each receiver’s journal **before the first local motor mark**. The science request follows mark 3 or 7, and its returning payment has a separate receipt. A silent-emitter control preserves the C flash while the receiver hears no later science pulse. Withdrawing C’s unit after the flash leaves the science door unchanged. Restoring C’s unit after an absorbed drive also preserves the original science route. All three receivers have identical pre-flash local prefixes across their own preparations.

**What counts as a comparison.** In the occupied case the observer compares two real entries in one notebook. When the original drive was absorbed or withheld, the receiver has no C-flash entry on that preparation. The last column compares its incoming door to the registered door on a matched copy. For a science pulse that stops at 109, no science bearing exists at the intended receiver. [Original and terminal reference tickets](references.json.gz) · [Protocols](PLAN.md)

## Does the next C payment repeat this bearing?

After the 29th motor mark, on a fresh copy of each original shot, the laboratory supplied C with one further grant. On **every originally driven, still-occupied preparation**, the subsequent C payment stopped at B (25) before reaching the observer. Where C was vacant, the one grant made no payment at all. The price-funded test supplies its independently measured threshold, one or two grants, and the source then does issue. These trials distinguish lack of emission from an emitted pulse missing its observer.

The later route depends on the preceding history. After the original drive was withheld on occupied C, a new C grant reached …788054 on **port 0** after emitter 8, but on **port 1** after emitter 97’s missed pulse. The earlier source-flash standard for that station is port 1. On another copy the laboratory restored C's original first outgoing door with locally paid jobs, collecting every commissioning product at its first recipient. Even with that same first door, a terminal source payment after the driven preparation could arrive through **port 2** at …788063 or …788054. None of these apparatus operations assigns an optical tangent or a straight-line direction to C.

## Repeating the source on a single running history

Give **one further grant at a time to C**. Let ordinary repair carry each payment until it first reaches the receiver or settles elsewhere. Collect each arriving unit at the receiver and retain every other change. The source and guide keep their new states between admissions; there is no re-aiming of a door. A grant number below counts admissions across the entire protocol, including misses. It measures no elapsed time.

| Receiver after a driven science shot | Emitter | Successive C arrivals in the first twelve grants, written as grant → port | First repeat of the original flash port |
|---|---|---|---:|
| …788053 | …788043 | 2 → 1, 5 → 0 | 5 |
| …788053 | …788046 | 5 → 0, 11 → 1 | 5 |
| …788063 | …788045 | 2 → 2, 4 → 2, 7 → 2, 12 → 2 | 16 |
| …788054 | 8 | 2 → 2, 4 → 1, 10 → 1 | 4 |
| …788054 | 15, science stopped | 2 → 2, 4 → 1, 8 → 1, 10 → 0 | 4 |
| …788054 | 97, science stopped | 2 → 2, 4 → 1, 10 → 1, 12 → 0 | 4 |

For …788063 we extended the registered twelve-grant comparison until its first original-port receipt or 96 grants. Its 16th grant reached port 1 on the source-on science history. Across the controls the first port-1 arrival took 16–20 grants. Both launch marks and both collar widths give the same results. Every reference payment in these sequences has a matching issue and receipt on the simulated patches. [Twelve-grant books](train.json.gz) · [Extended receiver books](extended.json.gz)

The observer can establish “I heard the same source through this door again,” including after its own science pulse missed. The observer also hears C on other doors. These records qualify a repeated port identification on an evolving guide. A physical bearing to a gravitating centre would require an independent propagation and direction calibration.

Run `python -IBS read.py` here to verify the original and subsequent receipts. In the reference simulator environment, `python -IB acquire.py`, `python -IB train.py` and `python -IB train.py --extend` reproduce the driven, withheld, silent, refill and post-switch controls on both Level 202 collars.
