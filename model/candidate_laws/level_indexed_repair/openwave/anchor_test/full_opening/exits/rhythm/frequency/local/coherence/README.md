# What does the second reading distinguish?

**2a and 2b · OW-03/30.** One payment to 32 distinguishes four preparations perfectly. With equal weights on two preparations at a time, the probability of each individual report at 18 can stay fixed while the mean clock increment at 32 shifts by one. The shift measures an ordinary coincidence. The weights come from the comparison we chose.

## The two readings

Use the [six-receipt releases](../START.md) on complete opening 1744, with presence bits $A,B$ for grants at 34 and 37. This retrospective comparison uses the launch indices. In each of five rounds $j=0,\ldots,4$, take the direct reports from 11 at 18. Subtract $240+12j$ from 18's issues and $300+15j$ from 11's credits since launch. In order, the five pairs of issue count and reported credit are

$$ (1,4+B),\ (2+B,6),\ (5,10),\ (7,12+A),\ (10,15). $$

The pulse detector fires at 1 for B and 7 for A. By matching payments and local order, all five reports precede receipt $129+6j$ at 32. That receipt from 21 gives marks $(420,416)+15j(1,1)$ for workers 0 and 11. Subtract them from the two marks delivered by 25 on **the very next receipt**.

| Grants | Change for 0 | Change for 11 |
|---|---:|---:|
| Neither | 0 | 0 |
| A | 2 | 2 |
| B | 0 | 3 |
| Both | 2 | 3 |

Compare equal shares of neither and both with equal shares of A and B. Each single report at 18 has the same distribution in the two pools. The mean change for 11 at 32 is **1.5 versus 2.5**. Adding the separate responses would give five on both. The delivered change is instead $\max(2A,3B)=2A+3B-2AB$. Thus at fixed marginal rates this mean measures the joint rate $P(A=B=1)$. The four rows hold individually. No assumption about natural source probabilities is needed for the table.

**Control.** The [checker](check.py) verifies 500 comparisons on [100 releases](../start.json.gz). On [288 earlier releases](../both.json.gz) with shift $k$ from [the timing plan](../BOTH.md), the same table holds at $j=k-10,k-9$. At $j=k-10$ the second report arrives at 2 instead of 3 on all 40 B-only releases. Even that report alone then distinguishes the pools. Both pulses still follow the presence bits. Run `python3 -IBS check.py` here.

## The quantum limit

The two pulse bits together already give the whole table. Preserving their **joint** distribution would preserve every outcome here. Any fixed quantum measurement representing the four exact mark pairs on four preparations needs dimension at least four if the entire preparation information reaches it through that system. Each of four effects must attain probability one on its preparation, hence has trace at least one. Their sum is the identity. Four diagonal labels suffice for these readings. This bound concerns a complete encoding of this experiment and imposes no bound on a subsystem receiving additional messages.

This leaves the [phase-sensitive effect](../../../../../../../../../../../Lean/EventAlgebra/PhaseInstrumentDetermination.lean#L116) open. To test for sensitivity beyond coincidence, hold the full two-pulse distribution fixed and change a preparation that can affect a later reading. The measured mark pair cannot do that on this family. No incompatible measurement, Born weights or quantum phase follows.
