# Can exposure alone show 5170's receipt sector?

**2a and 2b · OW-27 calibration.** Under the [microscopic team's echo comparison](../../../openwave/anchor_test/full_opening/exits/rhythm/second_choice/echoes/README.md), **no**. Start at observer 5170's credit 216. Stop the first time 4945 pays it. Equal exposure and identical starting and stopping packets require different answers on two releases.

Use the bounded Level 202 opening 1477, stock one, placement zero, joint clearance of 8192 each at 732 and 2124. Release one unit separately at each named worker. We selected the comparisons retrospectively from the [signed records and complete packets](relay_pair.json.gz). Both priorities give the same conclusions.

## The two gaps behind 3/4

On releases 4947 and 5172 the gap from 216 to 217 contains one round trip. The gap from 217 to 218 contains three. The echo hypothesis groups the calibrated replies at one effective date and transfers fixed directed durations, including handling, across preparations. With common round trip R the second fraction is $3/4$.

**Use 4945 as a third release.** The earlier releases stop at credit 218, sector 2. This one stops at 217, sector 1. All three start with the same packet from 5401 and stop with the same packet from 4945. The [installed sectors](../../../three_phase.py) follow the receipt count.

Equality of duration here needs just **one** calibrated split and transfer of directed durations. Cancel the common first payment $5170\to4947$ and final stretch $4724\to4945\to5166\to4945\to5170$. What remains is the [measured split](../../../openwave/anchor_test/full_opening/exits/rhythm/second_choice/echoes/LOOPS_PLAN.md) between opposite stations on the third loop.

| Release | Middle payments | Stop in echo units |
|---|---|---|
| 4945 | 4947 → 4726 → 4511 → 4724 | 4R |
| 4947 or 5172 | 4947 → **5170** → 4945 → 4724 | 4R |

Give a detector the same initial preparation, exposure duration and both endpoint packets. Withhold the release, interim events and stop ordinal. Its output distribution must repeat. On 4945 paired equally with either other release, mean sector error is at least **1/2**, in any dimension. If the two output distributions may differ by total variation $d$, the bound is $(1-d)/2$.

## Three sectors at equal exposure

Start again at 216. At fixed priority even the **complete** signed book and ordered list of delivered packets at 5170 agree across these releases. A gate can select one incoming contact uniformly before the run, independently of the release. Use the second payment from that contact, counting 216 itself for 5401. Withhold the contact choice and stop packet from the probe. The archive establishes the trigger positions. The isolated probe is proposed apparatus.

| Release | Cumulative dates from 216 through 221, in R | Stop at 54R | Sector |
|---|---|---:|---:|
| 5403 | 0, 1, 4, 54, 55, 58 | 219 | 0 |
| 5172 | 0, 1, 4, 53, 54, 57 | 220 | 1 |
| 4947 | 0, 1, 4, 50, 51, 54 | 221 | 2 |

Keep all nine combinations. The three stops at 54R use contacts 5401, 4947 and 4945 respectively. Their paths have equal forward and reverse counts on each contact. The common round trip alone suffices. Release 3892 also gives sector 0 at 54R. On the three equally weighted 54R cases, any one response distribution has mean sector error at least **2/3**, or **2/9** averaged over all nine combinations even if the other six are perfect. Uniform guessing among the required answers attains the pair and triple bounds.

**Tolerance.** Allow round-trip prices in a common interval of width $w$, fixed per contact. Relative to the second row, only one unmatched round trip per side remains in the first comparison and three in the last. The duration differences are at most $w$ and $3w$. If an independent detector's output varies by at most $L$ in total variation per duration unit, its mean error is at least $(2-4Lw)/3$. Sum the three success probabilities using the middle distribution as reference. No such sensitivity bound comes from the books alone.

These tests separate a receipt-driven dial from an elapsed-time reading **under the proposed calibration**. They neither measure the fraction independently nor exclude an instrument that responds to the intermediate payment.

Run [the replay](exposure_pair.py) with `python3 -IBS exposure_pair.py`.
