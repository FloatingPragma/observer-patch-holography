# Does 7 have a second phase to read?

**2a and 2b · Bounded Level 202 · q97.** At 7 the three reports from 54 have frequencies that would distinguish whole revolutions if two specified transitions were available. At 54 the same preparations give a more detailed table. Using both tables as spectral weights for the same transitions fails an exact comparison.

[Observer records](../../../loop_work/local/README.md) · [Books](../../../loop_work/local/books.json.gz) · [Count and path checks](marks.py) · [Two calendar choices at 7](README.md)

## Read both ends

Use the [54 and 7 registration](../../../loop_work/local/PLAN.md) on both short sources, Early and Late, with 25, 26 or 48 units at 33. Keep the common grants after U51 and U52. Count equally the 18 choices of zero, one or two units each at 48 and 75 and zero or one at 81. Every one of these twelve panels gives the same table. This is a retrospective census of 216 settings including repeated records.

| 54 receives from 75 | 54 receives from 81 | Latest 54 count at 7 on credit 262 | Count per panel |
|---|---|---|---|
| No | No | 146 | 5 |
| No | Yes | 148 | 5 |
| Yes | No | 148 | 4 |
| Yes | Yes | 149 | 4 |

At 7 the report is 146 on credit 261. It changes or stays put on 262 and persists on 263. In the first row 146 is the earlier report. The three payers at 7 are 0, 16 and 18. At 54 the incoming doors distinguish the two middle rows. The [replay](marks.py) takes both readings before checking their paths. The two [proposed timing assignments](../../../loop_work/local/README.md#do-the-two-travel-times-still-fit) have been tested on these histories at 48 units only.

## Which transitions agree?

Apply Emad Mostaque’s [logarithms of joint weights on specified projections](https://github.com/emad-ii/physics/blob/09ff338d7bfd2938abb1b9ae36c34fb6c6633587/Derivations/HorizonFlow.lean#L321-L340) and [agreement on common observables](https://github.com/emad-ii/physics/blob/09ff338d7bfd2938abb1b9ae36c34fb6c6633587/Derivations/HorizonFlow.lean#L440-L489) as a conditional finite test. A transition from weight $p$ to weight $q$ acquires the factor $\exp(iu\ln(q/p))$. The assignments below are additional hypotheses about the apparatus.

* At 7, take one spectral line per report. The weights in units of $1/18$ are $5,9,4$. The two transitions **into** 148 have gaps $\ln(9/5)$ and $\ln(9/4)$.
* At 54, take one line per pair of answers. The weights $5,5,4,4$ factor into a biased bit and a fair bit. The only nonzero gap magnitude is $\ln(5/4)$.

Identify the two outer lines and let the middle line of the first reader be any vector in the two middle lines of the second. From the low report 146, the detailed action on that vector has phases with gaps zero and $\ln(4/5)$. Neither equals $\ln(9/5)$. Hence no such identification gives the same continuous action on the transition into 148. The outer transition does agree, with gap $\ln(4/5)$. The commuting reports alone always agree on grouping the two middle rows. This calculation excludes the proposed identification of **transitions**. It leaves other representations and a classical price response open.

## A measurement that could resolve whole turns

If a separate instrument at 7 retains both complex transitions of the three-line proposal, their two phase changes determine a common real increment $u$ exactly. Two distinct increments giving both changes would make the log ratio rational, hence $(9/5)^m=(9/4)^n$ for nonzero integers. The prime five precludes that equality. One transition alone has a period.

Hold the contribution at 54 fixed. For the [shifted arrival](../INTERVAL.md), call the increments across credits 261 to 262 and 262 to 263 $u_1,u_2$. If the independent instrument has one positive rate in the proposed comparison units over these two gaps, then $u_1=r(1+d)$ and $u_2=r(1-d)$. The shift follows as

$$d=\frac{u_1-u_2}{u_1+u_2}.$$

The common rate cancels. Exact uniqueness gives no uniform resolution with phase errors and unbounded windings. A finite measurement would also need a range of possible increments and separation of the competing phase readings within that range. The paid reports supply neither transition. On the actual recorded sector advance every credit gives the same third turn. The two earlier delay assignments remain admissible on the order evidence.

Run `python3 -IBS marks.py` here. The [original check](../../../loop_work/local/relay.py) supplies the matched doors and ordinals for the same labels.
