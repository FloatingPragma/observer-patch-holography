# Equal numbers of purchases and equal durations

**2a and 2b · OW-26 and OW-27 · opening 1486.** A clock ratio proportional to the square root of the receipt ratio can fit every endpoint mark on [seven preparations](SEVEN.md) with repeating periods. Yet the duration of a purchase at 40 cannot itself be proportional to the square root of its receipt count under this local rule. The distinction changes a prediction for a clock interference experiment.

[Records](seven.json.gz) · [Clock family and failed linear conversion](RATE_LIMITS.md) · [Exact replay](whole_hold.py) · [Fixed-duration comparison](FRINGE.md)

## What the observers count

Use the last receipt of one purchase to the last receipt of the next at each station. Keep the 103 intervals within each row separate. Match the cuts independently. The acquisition gives the segmentation. Each gap uses its ending receipt number modulo three and the advance of the carried mark. Each row repeats the same local word of gap types. This is checked on both priorities. The counts are in phase order 0, 1, 2, with advances 0 and 3 within each phase.

| Row | j | R at 40 | Counts of gaps at 19 | Counts of gaps at 40 |
|---|---:|---:|---|---|
| 1 | 0 | 150 | 22, 44, 63, 3, 63, 3 | 7, 43, 42, 8, 35, 15 |
| 2 | 1 | 147 | 24, 42, 62, 4, 63, 3 | 6, 43, 40, 9, 35, 14 |
| 4 | 2 | 144 | 26, 40, 61, 5, 63, 3 | 5, 43, 38, 10, 35, 13 |

The middle row averages the other two counts in each column. For **any** fixed duration per gap type at each station, the middle period is also the average. The two local periods A at 19 and B at 40 therefore satisfy

$$
 2A_1=A_0+A_2,\qquad 2B_1=B_0+B_2 .
$$

Use row 4 here. Row 7 also has 144 receipts but its price counts at 40 differ. Even without matching periods across stations, $B_j\propto\sqrt{150-3j}$ violates the midpoint. With independent fractional tolerance e on each proposed period this requires

$$
 e\ge \frac{2\sqrt{147}-\sqrt{150}-\sqrt{144}}{2\sqrt{147}+\sqrt{150}+\sqrt{144}}>26\times10^{-6}.
$$

An identical extra interval at each cut preserves the midpoint. A correction that varies unevenly across the three rows can break it. [Six earlier advances](SIX_BITS.md) suffice to fit even the absolute square-root periods with a fixed table that sets the gap before the next receipt. Five earlier advances and phase alone cannot. The midpoint tests the duration rule and does not identify a power of the count.

## A prediction for equal numbers of purchases

Use copies of the [interference experiment](FRINGE.md#a-quantum-prediction-with-one-scan-withheld). Let each arm accumulate phase over the same number H of its **own** complete intervals as defined here. Require controlled entry, pausing and exit, stationary internal transitions, the same two preparations of the clock on the arms, and independently matched readout gates. Allow a different fixed frequency at each station. Remove any repeatable phase from opening and closing by a zero-hold measurement in the same trial. With $Z_j$ the normalized unit complex fringe after this correction,

$$
 Z_j=\exp[iH(\omega_{19}A_j-\omega_{40}B_j)],\qquad
 \boxed{Z_1^2=Z_0 Z_2}.
$$

This requires no unwrapping of phases. If the corrected complex errors are at most e and the readings are projected into the unit disk, reject for a residual above $4e$ by the triangle inequality. A variable detuning or an uncontrolled hold can break the identity. A test with the **same proper duration** on 40 across trials uses [a different interpolation](FRINGE.md). A count of purchases alone cannot implement that instruction. Neither the paths nor any such fringe was measured here.

## A consistent rate comparison

Suppose the two local periods correspond to the same span in each trial's stationary comparison, without requiring simultaneous starts. Set units at each station so $A_0=B_0=1$. Write $A_j=1-jd,\ B_j=1-jk$. The proposed ratios are $A_j/B_j=1,y,z$ with $y=\sqrt{50/49}$ and $z=\sqrt{25/24}$. The two equations force

$$
 k=\frac{1+z-2y}{2(z-y)},\qquad d=1-y(1-k).
$$

Thus **row 4 compared with row 1** predicts 0.989847 at 19 and 0.969848 at 40, rounded to six decimals. No absolute time unit is needed. Both ratios are for local periods measured within a station.

Here is a positive table attaining those predictions. Set $v=370/10^6,\ c=1400/10^6,\ H'=7300/10^6$ and

$$
 a=(1-47d-129v-3c)/66,\qquad u=k-2v,\qquad
 b=u+(1-50k-23(H'-v))/43.
$$

| Station | Six local prices in the order above |
|---|---|
| 19 | $a,a+d,v,v+d,v,c$ |
| 40 | $u,b,v,H',v,H'$ |

At 19 give the exceptional advance of two at receipt 3 the same duration as an advance of three. Date the first receipt at 19 at zero. Convert 40's gaps by $\sqrt{150/R}$ and assign its first receipt dates $(-10750,-6200,-2220)/10^6$ respectively for $R=150,147,144$. These offsets are fitted choices of origin. No station consults the other book to price its next gap.

The reader checks the period identities as affine functions of d and k at both stations on **all seven** allocations. Integer enclosures of the radicals and gap sums leave over 1/4000 of the first period between every carried receipt within the block and the reading that reports it. This constructs a fit to the delivered orders, including across cuts. The [extra precedence from the grant controller](ONE_BOUNDARY.md) would exclude the fit. The time conversion and the physical oscillator remain separate premises.

Run `python3 -IBS whole_hold.py`.
