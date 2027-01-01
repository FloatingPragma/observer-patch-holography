# How much waiting can hide the difference between W's returns?

**2a and 2b · OW-27 calibration · bounded Level 202.** W records 150 returns on 15 preparations. There are 21 distinct paths from an issue by W to its next receipt. A common assignment of positive durations can give all 21 the same elapsed time if the largest step can cost at least **97 times** the smallest. Below that threshold the records force a difference. Three comparisons of sums at W give the sharp bound for every permitted ratio.

[Measured preparations and clocks](../../../experiments/source_cone_geometry/free_release/ow26_closure/source_normalization/clock_readout/README.md) · [Signed books](../../../experiments/source_cone_geometry/free_release/ow26_closure/source_normalization/clock_readout/sealed.json.gz) · [Timing assignments](durations.csv) · [Exact replay](check.py)

## What W measures

A, B and C are 7, 25 and the station ending 788037. Form a chosen subset directly or by paying from 2 in order B, A, C and filling any remaining chosen sites directly. Apply three grants together at 2. After clearance give W (ending 788144) 17 successive single grants, clearing after each. A separate copy prices the same [three exterior jobs](../../../experiments/source_cone_geometry/free_release/ow26_closure/source_normalization/README.md). On the 15 preparations that bill is six less the number of chosen sites.

W identifies an excursion by its launch and the next incoming ticket within the same grant. An excursion starts **on issue**. If another issue follows a receipt, the wait at W before that issue is excluded from the new excursion. We also check cumulative intervals that include those waits. A grant with no return contributes no interval. W counts receipts on its own clock. Matching both ends of the directed contacts along the single moving excess unit identifies each route. The grant number labels the preparation protocol. It supplies no duration.

**Timing hypothesis.** In common units let a first step cost $c(W,v)$ for the launch contact. An internal step from $v$ to $z$ following receipt from $u$ costs $c(u,v,z)$. This includes the wait at $v$ and the next transfer. Use the same costs whenever those addresses recur, on every tested preparation. Assume every step lies in $[g,Rg]$ with $g>0$. The subclass with a common transfer time $g$ and a nonnegative supplement on each internal turn suffices for all the constructions below. No calibrated value of $g$ or upper limit $R$ is inferred from receipt counts.

## Three comparisons give the exact range

Write $T_i$ for the elapsed time of route $i$ in the [reader](check.py), ordered by number of contacts and then by the full address sequence. These seven routes all occur from the **first issue to the first return** of their listed probe. The direct column names grants in addition to those paid by 2.

| Route | Sites paid by 2 | Direct | Probe at W | Contacts |
|---:|---|---|---:|---:|
| 0 | none | A, B | 17 | 2 |
| 3 | none | B, C | 12 | 4 |
| 10 | none | A, B | 9 | 24 |
| 12 | none | A | 12 | 32 |
| 15 | B | none | 12 | 38 |
| 19 | B | C | 9 | 72 |
| 20 | B, A | none | 9 | 74 |

Route 0 goes from W to the station ending 788049 and straight back. Write $h$ for the cost of the return step there, including handling. In each row below cancel identical launch contacts and identical ordered turns, with multiplicities. **The only term left on the right is $h$.** The left retains the displayed number of steps, each at least $g$.

| Left | Right | Remaining left steps |
|---|---|---:|
| $T_{20}$ | $T_0$ | 73 |
| $T_{10}+T_{19}$ | $T_0+T_3$ | 91 |
| $T_{10}+T_{15}+T_{19}$ | $T_0+T_3+T_{12}$ | 97 |

For example, if an independent calibration gives $h<91g$, the second sum on the left is strictly larger. All four preparations in that comparison cost four grants. The comparison needs no cap on any other step. Even a bound $T_0<92g$ suffices since the launch costs at least $g$.

Let $D$ be the longest minus shortest excursion time across all 21 paths. A difference of two sums of $n$ times is at most $nD$. Using $h\le Rg$ therefore gives

$$
\min D/g=\max\left(0,\ 73-R,\ (91-R)/2,\ (97-R)/3\right).
$$

**Attainment.** The [table](durations.csv) lists step durations in units of $g$ by incoming address, station and outgoing address. W denotes the observer, three-digit codes are unique suffixes on these paths, and shorter addresses are written in full. Launches and unlisted turns cost one. The following extrema are checked over every path.

| Allowed ratio | Assignment | Minimum | Maximum | Difference |
|---:|---|---:|---:|---:|
| 1 | All ones | 2 | 74 | 72 |
| 55 | `all55` | 56 | 74 | 18 |
| 79 | `all79` | 80 | 86 | 6 |
| 97 | `all97` | 98 | 98 | 0 |

Linearly interpolate the **costs** between adjacent columns. Every route time interpolates linearly and the difference between the extremes is at most the interpolated difference. The lower bound is linear on those same intervals, so equality holds throughout. Keep `all97` for any larger cap. In particular, even without an upper bound on any other turn, a tie on every route forces $h\ge97g$, with equality possible.

## Comparisons at the same price

If comparisons are restricted to one bill, even allowing a separate cost table for that bill, the following thresholds are sharp. The reader selects the routes from the measured purchase records. A route may occur under several bills.

| Bill in grants | Distinct routes | Least ratio for a complete tie | Left versus right certificate | Assignment |
|---:|---:|---:|---|---|
| 3 | 10 | 33 | $T_{14}$ versus $T_0$ | `bill3` |
| 4 | 16 | 91 | $T_{10}+T_{19}$ versus $T_0+T_3$ | `bill4` |
| 5 | 10 | 43 | $T_{16}$ versus $T_0$ | `bill5` |
| 6 | 6 | 3 | $T_3$ versus $T_0$ | `bill6` |

Again the right retains only $h$ and the left retains exactly the listed threshold in steps. Each table achieves the tie at one more unit than the threshold. Route 14 is the second excursion of direct ABC on probe 15. Route 16 is the first of direct C on probe 12. For the blank use probes 17 and 14 for routes 3 and 0. Equal price by itself imposes no common time per step.

## Checking elapsed time across several returns

Compare direct ABC with B paid through 2 and A and C direct. Measure from W's first launch to the third receipt on probe nine and the second on twelve. The contact counts are 8 versus 42 and 6 versus 4 respectively. Under `all97` every transfer costs one before supplements and all turns at W have zero supplement. Keep W's incoming address between returns. The totals are **294 versus 294 and 196 versus 196**. A common extra wait $w$ at W between returns adds $2w$ to both ninth probes and $w$ to both twelfth probes. This also allows a strictly positive local wait. To stay within the same cap take $0\le w\le96g$. The replay checks every cumulative return with the actual turn at W, including probes with multiple receipts.

## Two tests of whether the incoming address matters

With a cost for each directed contact independent of the incoming address, the 21 by 92 matrix of contact counts has rank 19. Matching the multisets of directed contacts gives exactly two independent linear balances,

$$
T_{17}+T_{12}+T_3=T_{10}+T_9+T_{16},\qquad
T_{19}+T_{14}+T_{11}=T_{18}+T_{15}+T_{13}.
$$

Thus W can reserve two times and predict them from the others. A violation excludes a common directed-contact rule. Passing both still leaves inequalities from positivity to check. The reader prints an example of every route as preparation, grant number and return number.

The matrix counting only internal turns has rank 21. The assignment `all97` is strictly positive and ties the times. With arbitrary positive turn costs and no fixed upper ratio, every sufficiently small change of the 21 times can therefore be realized by perturbing a nonsingular set of 21 columns. **Every ordering of the distinct routes is possible.** This still works for a common unit transfer with nonnegative handling. Before perturbing, double every internal step of `all97` and leave each launch at one. Every path now takes $1+2(98-1)=195$ units, with at least one unit of handling at each internal station.

**What remains to measure.** The present clocks count deliveries. A calibration bounding the immediate return at 788049 against a minimum transfer duration would turn the appropriate inequality into an elapsed-time prediction. More general memory, preparation-dependent travel or independent changes of time units can defeat the comparison. These records alone give no bent bearing, proper delay or gravitational origin for a delay. The OpenWave row remains open.

Run `python3 -IBS check.py` here. It verifies the original six-reader predictions and bills, reconstructs 2,615 payments directly from signed endpoints, checks all integer certificates and computes the two ranks over the rationals. [The original acquisition](../../../experiments/source_cone_geometry/free_release/ow26_closure/source_normalization/clock_readout/acquire.py) reproduces the records on two collar widths.
