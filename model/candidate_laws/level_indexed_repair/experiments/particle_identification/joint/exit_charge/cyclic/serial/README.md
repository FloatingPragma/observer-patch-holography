# Three catchers read the signed chamber response

On the prepared Level 202 ring, three exterior catchers can distinguish all 320 enrolled openings, including all five values of the [independently calibrated signed response](../README.md). They count payments from their own ring neighbors before a separate neighbor pays to close each trial. Each signed class accounts for 64 openings.

| Catcher index | Catcher | Ring payer | Closing payer |
|---|---:|---:|---:|
| 0 | 32670726 | 32670721 | 32670723 |
| 2 | 33363974 | 33363969 | 33363971 |
| 4 | 32674310 | 32674305 | 32674307 |

Start with a single resident at each ring station and an empty exterior. Number the six ring sources in the order used in the parent experiment. Grant one unit successively at sources `024135`, then `153042`, then `450321`, waiting for clearance after each grant. Each six-grant block restores all six ring doors and pays each catcher once. Its first two outward doors point away from the ring. Across the three blocks, every catcher sends one unit to each of two distinct exterior neighbors, where it parks. The complete ring and catcher journals confirm zero return payments. No reset or intervention occurs between grants in the science run.

**Readout.** At each of the 19 funded prefixes, including zero, prepare a matched continuation and give each of the three closing payers two units. Freeze this copy on the half-visit when all three catchers receive a closing payment. The closing payer and catcher both record that contact. Each catcher counts prior payments from its ring neighbor. The difference of successive counts locates its single hit in each block, including trials with no new science payment. The match between preparation copies and the common source order are supplied. All 6,080 closing trials reproduce on physical collars of widths two and four.

For example, openings `020200` and `022200` have signed readings 4 and 2. Catcher 33363974 receives its second-block payment on launch 1 for the former and launch 6 for the latter. The other eight entries of their nine-position readings agree. Across the whole roster all 320 nine-position words differ. Without closing comparisons every opening gives the same complete unmarked word `05 05 00 05 01` on each of these three catchers. The protocol therefore requires the additional paid comparisons. It establishes an observable response of this prepared ring and boundary. Its relation to an independently measured electric charge remains open.

**How many catchers?** Give each catcher the exact launch index of its receipt in every possible restoring permutation of the six sources. Replaying all 720 orders on the archived one-grant maps gives the following limits. The scores use equal weights on the 320 openings. Since each block restores the interior, identical complete answer lists also remain identical under adaptive choices among these blocks, while the exterior remains absorbing.

| Catchers observed | Best correct signed readings | Pairs of different signed readings with identical complete answers |
|---|---:|---:|
| One | 224 / 320 | 411 |
| Two adjacent | 260 / 320 | 136 |
| Two separated by two edges | 290 / 320 | 44 |
| Two opposite | 300 / 320 | 23 |

Three is the minimum for exact decoding within this restoring-block, hit-position protocol. Longer unguarded runs can return payments through the rim, as in the [forty-grant control](../README.md). Other source and detector programs require their own calibration.

The source order and catchers were selected using the older single-launch records before acquiring the closing trials. From this directory, run `python3 -IB read.py` for the standard-library check or `python3 -IB acquire.py` with the project's NumPy and native C engine to reproduce the archive. [Acquisition plan](PLAN.md) · [Paid books](books.json.gz)
