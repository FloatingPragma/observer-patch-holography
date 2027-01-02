# How two clocks can measure a source

**2a and 2b · OW-19, OW-26 and OW-27 · bounded Level 202 opening 1486.** The observers can weigh a hidden supply in **units of admitted work**. Independently, 19 with 40 and 8 with 23 recover how much went to each side. With two extra local payer counts, 8 and 23 recover all four individual amounts. This predicts what other observers record from the same source. No duration in seconds, energy, radius or gravity enters the decoder.

[Data](profiles.json.gz) · [Acquisition](acquire_profile.py) · [Decoder](work_profile.py) · [Sharp passive limit](#without-probes) · [Clock bounds](PERIOD_CLOCK.md)

## A measurement at two pairs of stations

At first clearance give 10 one unit, let the workers clear, and repeat to make 72 such probes. Separately admit an unknown amount at each of 21, 38, 10 and 3. Allow arbitrary timing and wait for clearance. Then repeat the 72 probes. The observers know the contacts and which periods were probes. They know the two ends of the exposure and the allowed funding sites. They receive no grant counts, private balances, starting phases, durations or admission boundaries within it.

| Who compares | What they keep | What they can predict |
|---|---|---|
| 19 and 40 | Each observer's receipt count in each probe and in the exposure | Amount at 21 and 3 together, amount at 38 and 10 together, and how many ticks 8 and 23 recorded |
| 8 and 23 | The same kinds of counts on their own clocks. Only 24 probes at each end are needed | The same two amounts, and the tick counts at 19 and 40 |
| 8 and 23 | Also how often 21 paid 8 and 38 paid 23 during the exposure | The separate amounts at all four sites |

Every tick here is a local credit. Silence within a marked interval reads zero. Probes change the books and cost work. Their costs stay outside the exposure. No registration of a shared time or uniform tick period is required. The pairs are called inner and outer only by contact order.

We tested 32 allocations from 0 to 104 units, four [earlier preparations](PAYMENTS.md) and three admission modes. Admit all together, split the list of units at alternate positions and interrupt after two half-visits, or clear the first part before the second. Both worker traversals gave identical bytes. **All 384 exposure records gave the correct four amounts.** Each prediction was compared with each donor's issues minus receipts. The opening was chosen using the earlier experiments. The two controls below and the profile comparison were forecast before acquisition. These trials share preparations and do not give 384 independent samples.

A further check uses the 24 post-exposure observations at 8 and 23 to predict the next 48 single-probe responses. All 18,432 such responses agree at all eight books. This check was added after acquisition. The return on a [separate pair of histories](RETURN.md) tests which tick carries a named payment.

## Without probes

Suppose only that the exposure begins and ends at clearance. Let R count payments from the four central sites to 8 or 23, and Q count those in the reverse direction. Let N be total central funding. Then
$$
 \boxed{|N-(2R-Q)|\le4.}
$$
Internal central transfers cancel in the sum of their books. Thus $N=R-Q+C$ where C counts central payments directly to collection. At each central worker one door pays a boundary observer and one pays collection. The cyclic order makes their counts differ by at most one. Sum over the four workers. More generally the same argument gives an error of at most the number of such pairs of doors on a boundary with equal numbers of observed and collecting doors at each worker. A stock change or unresolved flight needs its own correction.

This bound is **sharp even if all four exterior observers pool their entire signed contact words** during the exposure. On [new continuations](blind.json.gz) prepare with nine single units at 21, then two at 3 on command zero or one at 10 and one at 3 on command one. Clear after every unit. Compare these nested windows.

| Exposure | Admissions | R | Q | Estimate |
|---|---:|---:|---:|---:|
| Middle | 21, 21 | 5 | 4 | 6 |
| Extended | (21, 38, 10, 3), then the middle, then (21, 21, 10, 3) | 5 | 4 | 6 |

The first and last groups give no exterior entries. The entire records of 19, 8, 23 and 40 within the windows coincide. Any estimate on those words alone makes an error of at least four in one case. This comparison hides the initial and terminal phases at the donors and the number of releases. It concerns two choices of observed interval on the same run. Across the 384 other exposures the passive estimate minus funding ranged from −2 to +1. [Acquisition](acquire_blind.py) · [Direct check](passive_work.py)

## Exact recovery with probes

The [cleared reports](../phase_marks/DOORS.md) record the next outgoing door at each worker. There are 2,080 reports. Construct the response to one extra unit at 10 by following the sole surplus until collection. Repeat. For each initial report retain just the two receiver counts per question. For 19 and 40, 71 questions give 2,079 different words and 72 give 2,080. For 8 and 23 the corresponding lengths are 23 and 24. This is the first separating length for a fresh unknown report with this fixed probe. Correlated endpoint information may shorten the second sequence. Use the report **after** the first sequence and **before** the second. In the common run 8 and 23 propagate their identified report through the extra 48 initial questions.

Call those endpoint reports h and k. Number doors from zero. For an internal directed contact $u\to v$ with door number j write
$$
 p_{uv}=[k_u>j]-[h_u>j],\qquad
 \delta_u=k_u-h_u,\qquad d_u=\delta_u-\sum_{v\sim u}p_{vu}.
$$
Only working neighbours enter the sum. For some integer $t_u$ worker u issues $3t_u+\delta_u$ times, paying v exactly $t_u+p_{uv}$ times. This follows by counting complete turns and the two end pieces. Subtract the receipts. At clearance the admitted amount is
$$
 g_u=3t_u-\sum_{v\sim u}t_v+d_u .
$$
Use $(a,b,l,r)=(19,8,21,3)$ on the left and $(40,23,38,10)$ on the right. Neither a nor b receives external funding. Either one's receipt count $c_u$ gives $t_u=(c_u-\delta_u)/3$. Now
$$
 t_b=3t_a+d_a,\qquad J=t_l+t_r=3t_b-t_a+d_b.
$$
With $J'$ the other side's value, the amount on this side is
$$
 g_l+g_r=3J-2t_b-J'+d_l+d_r .
$$
This also predicts the other pair's clocks from $c_u=3t_u+\delta_u$. If b counts receipts from l alone, subtract $p_{lb}$ to get $t_l$. Subtraction from J gives $t_r$. All individual amounts now follow. These identities use neither a guessed time of admission nor a tracked identity for the unit in transit.

When the endpoint reports coincide, put $a=c_{19}/3$ and $b=c_{40}/3$ here only. Then $c_8=9a$, $c_{23}=9b$ and the two amounts reduce to $18a-8b$ and $18b-8a$. Thus **ten units of total work per combined leaf turn** is fixed by these contacts. A turn need not take a fixed physical duration.

## Which additive amount can these readings measure?

Suppose a quantity depends only on the central allocation, adds under combining allocations and is recoverable for every central dose from the two exposure counts and the probe responses. Additivity on nonnegative integer allocations gives four weights $w_u$, the prices of one grant at each site. No equality of prices is assumed.

Use the order (21,38,10,3). Compare the pairs
$$
 (3,0,1,0)\sim(0,1,0,3),\qquad
 (0,3,0,1)\sim(1,0,3,0).
$$
For every initial report these pairs have the same final doors and identical counts at **all four** exterior stations. The first pair ran in the native menu. The finite check verifies both on all 2,080 starts by single payments. [Independence of totals](../../RULE.md#1--substrate-and-local-transition) extends the result to joint and interrupted admissions. Only future responses of the ordinary contact and counting apparatus are identified. Earlier order, stored payloads and other instruments can retain distinctions.

Consequently $3(w_{21}-w_3)=w_{38}-w_{10}$ and $3(w_{38}-w_{10})=w_{21}-w_3$. Both differences vanish. Conversely the recovered side totals give every such amount. Thus **the full family is one price per side**. If exchanging the two sides preserves the proposed quantity, one common price times N is forced. That extra symmetry is a test for the proposed quantity.

With only 19, even after also granting the endpoint reports, compare $(0,9,9,0)$ with $(4,0,0,4)$. The first gives exactly three more ticks at 40, nine more at 23 and no difference at 19 or 8. Subsequent probes see identical doors. Thus a left observer alone could recover only prices in the ratio $9:4$ for left versus right. With the endpoint reports this combination follows from the left count and the known boundary corrections. Exchange sides for 40. The same restrictions hold for a uniformly bounded absolute error on arbitrarily large allocations in the mathematical rule. Concatenating indistinguishable pairs multiplies a price discrepancy without changing the two alternatives' matching reports.

This constrains the identification of a candidate source. A physical source energy could depend on clock rates, preparation or fields that this restricted reader drops. The result supplies no rest energy per grant, no conversion to a redshifted excitation in the [mass bound](../../experiments/tidal_shape/registration/sky/MASS.md#what-the-gravity-implication-needs), and no evidence that a probe moves or light deflects. In particular the [variance of four separate contributions](STREAM.md) can change with identical admitted work.

## Reproduce

Use Python 3.10 or later in this directory. Run **python3 -IBS passive_work.py** and **python3 -IBS work_profile.py**. These need [standalone.py](standalone.py) and the two local data files only. The held donor books give independent labels for the decoder. For native regeneration run **python3 -IB acquire_blind.py** and **python3 -IB acquire_profile.py** in the reference environment.
