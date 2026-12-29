# Two target dates distinguish four arrival patterns

Witness **32676887** identifies which of four pulse trains reached target **32676884** from two repetitions of the same preparation. On its first receipt the witness reads the original date written at the target. All four trains send the witness the same payment and leave the target able to pay sixteen further tasks. A separate four-unit endowment buys all sixteen tasks as well. The discriminating quantity is the sequence of arrival dates. [Plan](PLAN.md) · [65 preparations and paid reports](receipts.json.gz)

### What the target dates (2a, 2b)

The first dose follows the original 1940 → 32676979 → target route through 5,162 transfers, including the intervening optical guide. Three later signal pulses come from 32676979. On each turn through its three doors that payer sends one payment to the target. Independently, B = 32676891 sends thirteen reference payments, also by complete turns. The bin of a science pulse counts how many reference payments arrived before it. The experimenter holds the target's outward service until the train ends. The target starts with one resident; this mounted protocol differs from the vacant, freely paying target of the [single-arrival memory test](../arrival_memory/README.md).

The target starts with bit 1. Before reference payment $k$, a tagger with bit 2 pays B. On receiving B's tagged payment, the target seals the first page for marks {1,2}. A reference in bin $k$ arrives **before** a signal pulse assigned to that bin. After thirteen reference payments the target issues once to W. W starts with bit 4, so it inherits the original page rather than sealing its own. W's first raw receipt is `1d` in all 65 copies. The payment and W's own receipt date alone cannot reveal the train.

| Science pulse bins | Target date read by W, tag on reference 6 | Target date read by W, tag on reference 8 | Further payments T can fund |
|---|---:|---:|---:|
| 0, 2, 4, 6 | 9 | 12 | 16 |
| 0, 3, 6, 9 | 8 | 11 | 16 |
| 0, 4, 8, 12 | 8 | 10 | 16 |
| 0, 1, 5, 10 | 9 | 11 | 16 |
| No science pulses | 6 | 8 | 12 |
| Four units deposited directly at T | 6 | 8 | 16 |

Reference 8 distinguishes the three regular spacings but the irregular train imitates spacing 3 there. Reference 6 separates that pair. None of the thirteen individual settings distinguishes all four trains. With the first optical arrival replaced by a payment from its last payer, the complete subsequent words agree at both tested indices. The later pulses on both programmes are locally supplied by the last payer.

For the local-first studies, repeat the preparation with the tag before every reference in turn. If $n_j$ is the number of signal arrivals in bin $j$, the page reads $s_k=k+\sum_{j<k} n_j$. With $s_0=0$, the difference $s_{k+1}-s_k-1$ recovers $n_k$ for each bin from 0 through 12. The reader reconstructs each enrolled train exactly. This requires repeatable preparations. The witness gets one date per run.

**Authorship control.** On the spacing-3 train tagged at reference 8, removing W's opening bit leaves its incoming word unchanged. The target still writes on credit 11. W now seals its own first {1,2} page on **W's credit 1**, preventing the target original from occupying that slot. Checking the author as well as the date is essential.

The native acquisitions agree on collars two and three of the Level 202 chart. These readings establish the time profile of a four-pulse drive in units of local reference receipts. They do not resolve phase advance inside an individual incoming pulse, a target energy level, or a conversion from one grant to a photon energy. [Earlier work and receiver phase calibration](../../loss/work/frequency/README.md)

Run `python3 -IBS read.py` to check the initial state against the original path, every local grant and both halves of every payment, the first page and all terminal tasks. Run `python -IB acquire.py` in the simulator environment for both collars. [Cold reader](read.py) · [Native acquisition](acquire.py)
