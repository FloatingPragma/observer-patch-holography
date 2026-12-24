# Can two final signs report a count from one release?

[Fold](../README.md) · [Plan](DIAL_PLAN.md) · [Service](dial.py) · [Branch calculation](test_dial.py) · [Counts](dial.json)

**2a · Observer measurements.** Yes, between zero and three positive triggers on this apparatus. Give a reader only the last two signs. On both spheres it recovered every ordinary count. Every release used 31 questions. Removing either retained direction lost information. The final law remains open.

## What an observer reads

Homes 2 and 3, or 10 and 13 on the refinement, use the marked seam (6,0). A positive first parity in each group of nine questions triggers an advance. Let $n$ count these advances. The last two measured signs in order are

| $n$ | Fast | Slow |
|---:|:---:|:---:|
| 0 | + | + |
| 1 | − | + |
| 2 | + | − |
| 3 | − | − |

The reader receives no prefix or direction settings. The terminal controller does more. It orients the two questions using helper corrections and uses the fast answer to select the slow axis. The registered terminal settings have no inputs from the three triggers or from either intervention answer.

## Why this works

An attempt uses data Z times helper X, with answer $s$. Read the helper along $sY$ on an advance, or along Z on a pause, with answer $t$. Then reset it along Z. If the starting helper pole is $hZ$, the data's transverse response turns by a quarter turn on an advance and stays still on a pause, in each case multiplied by $ht$. This follows by conditioning the two signs in [Fold's table](../QUANTUM.md). For example, after the first parity, the aligned X and Y means on the data vanish. Their products with helper Z equal $h$ times the original corresponding means. Their products with helper Y equal $-hs$ times the original Y and $hs$ times the original X respectively. The second answer is fair and restores the stated components. The helper factors before reset.

Use the same trigger for two attempts on the fast tip and one on the slow tip. Both start along X. In their corrected frames they have turned by $n\pi$ and $n\pi/2$. Measure fast X. If positive measure slow X, otherwise slow Y. The decoder returns one for fast minus plus two for slow minus. No controller needs to count the triggers. The fixed script still supplies which comparisons advance the hands.

The corrections are the products of $ht$ for each hand. The two correction bits are jointly fair conditional on a fixed trigger history. The last fast tilt is fair given earlier signs, and the last slow tilt is fair even given that fast correction. One can therefore hide the chart masks from the reader without using them as a second count channel. This does not claim secrecy against someone with the whole book. The two signs are the fewest binary outputs for four possibilities. The register aliases after four advances.

## What happens if a hand loses its phase?

Before the final questions, insert two Z tests. In the ordinary arm both act on the helper. In each other arm one or both act on the corresponding hand. A Z test destroys the hand's transverse contrast. Its later transverse answer is fair. Loss of the fast bit alone still leaves the slow bit correct when the fast answer happened to be right. Losing both gives four equiprobable reports given **each** trigger history.

The exact test compiles the actual registered choices into binary decision trees. After an answer it merges branches only if the residual settings, complete prediction table, trigger history and terminal answers coincide. It sums the positive branches with rational weights. Ordinary readings are certain and the one-hand and two-hand success probabilities are $1/2$ and $1/4$. The check verifies the uniform four-sign-pair distribution under both cuts, including the rare trigger histories.

| Homes | Counts 0, 1, 2, 3 in the ordinary arm | Ordinary correct | Fast lost | Slow lost | Both lost |
|---:|---|---:|---:|---:|---:|
| 20 | 55, 182, 211, 64 | 512 | 267 | 275 | 122 |
| 80 | 69, 164, 212, 67 | 512 | 244 | 257 | 136 |

Each success column is out of 512. The eight fractions agree within the registered simultaneous Hoeffding radius 0.085 rounded upward under fresh independent ideal proposals. A classical device with access to the count and intervention settings could emulate this table. It establishes a count under specified operations. It leaves the duration between two questions unconstrained.

## Replay

The [plan](DIAL_PLAN.md) gives the seed blocks. Each matrix has true count in rows and decoded count in columns. Hash the packed questions and all deliveries with SHA-256, hash the resulting binary digests in groups of 64, then hash the group digests in arm and seed order. The first release per group runs again with reversed service.

~~~sh
python -m model.candidate_laws.fold.transfer.dial --workers 4
python -m pytest -q model/candidate_laws/fold/transfer/test_dial.py
~~~
