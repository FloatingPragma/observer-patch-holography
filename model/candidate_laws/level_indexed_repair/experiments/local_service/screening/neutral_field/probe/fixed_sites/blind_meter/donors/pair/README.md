# The first probe separates one grant at 33 from two at 35 and 37

Observer **26** sent its first post-source probe through side 1 to **37** after one grant at 33. After one grant each at 35 and 37, it sent the same probe through side 0 to **17**. Each payee confirmed its first probe receipt. The complete paths took 47 and 14 payments respectively, including collection. Both receiving priorities gave these readings on fresh Level 0 seed 6253. Absolute source dates and the hidden source books were excluded from the comparison. [Registered comparison](PLAN.md) · [Paid probe records](books.json.gz) · [All readings and local ordinals](readings.json)

All three arms began at the same settled cut after a funded 38-station prescan. The blank and the single at 33 produced identical paid books on the first two probes. On probe three, their first directional difference was the sixth payment. Station 33 paid 20 in the single-source arm and 24 in the blank. Each arm received the same number of independent probes from 26. The first outgoing sides seen across the complete post-source scan identify **24** stations whose ready sides had differed between the single and double preparations at source clearance. [Reproduce with ordinary service](acquire.py) · [Source books opened for scoring](sealed.json.gz)

## Why a complete scan must distinguish them on any common all-one opening

The [original donor reading](../README.md) used all ten grounded binary components and **one** ternary component. It gives word 640 and ternary zero on both preparations. The same roster supports eight independent ternary components. On each working site $u$, a grounded weight $q$ satisfies $\sum_{v\text{ at the three doors of }u}q(v)=0\bmod3$, with $q=0$ at collection. In station order the free coordinates are 28, 29, 30, 31, 34, 35, 36 and 37. Setting coordinate 35 to one and the seven other free coordinates to zero gives a solution with $q(33)=-1,\ q(35)=+1,\ q(37)=0$. This extra component was selected after the earlier collision was found. All eight components can be read from the same probe tickets. [Equations, basis and paid-side decoder](read.py)

| Hidden source | Original binary word / ternary | Extra component 35 | Extra component 37 |
|---|---|---:|---:|
| Blank | 0 / 0 | 0 | 0 |
| One at 33 | 640 / 0 | −1 | −1 |
| One each at 35 and 37 | 640 / 0 | +1 | +1 |

For any grounded component, its paid-side offset changes by $q(u)-q(v)$ when $u$ pays $v$. At two all-one clearances the sum of the offset changes therefore equals the hidden grant weight. From any common such opening, identical final sides would give identical final offsets. The two different component-35 readings rule that out. A full train from 26 reaches every working station, whose first issue reveals its side at source clearance. **Some directional ticket must differ**, although the first payer need not be 26 on a different preparation. [Inventory and finite coverage implications](../../Scan.lean)

**A complete count through two grants.** The earlier ten-bit word and one ternary component leave 36 distinct-site pairs equal to a possible single. With all ten binary and all eight ternary components, **all 780 unordered programs containing zero, one or two grants on these 38 sites have distinct signatures**. The 703 distinct-site pairs differ from one another and have nonzero binary words. The 38 same-site doubles have zero binary words and 38 different nonzero ternary vectors. None of the 741 doubles matches a single or the blank. This enumeration uses the finite additivity theorem and the commissioned roster. The experiment directly tested the pair at 35 and 37 against the single at 33 and the blank. [Enumeration and controls](readings.json)

The two-grant limit is sharp for future probe directions. Three grants at 35 make one full local turn and leave the working stocks and ready doors that one grant each at 22 and 28 would leave. The collector receives the extra unit. On the held opening even the subsequent carried labels agreed. [Two indistinguishable histories and their shared receipts](ceiling/README.md)

Run `python3 -IBS read.py` to verify the stored tickets and all source pairs. Run `python3 -IB acquire.py` with the candidate’s native dependencies to regenerate the books.
