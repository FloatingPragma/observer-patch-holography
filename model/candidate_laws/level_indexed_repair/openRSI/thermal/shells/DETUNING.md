# How much of the clock shift could be an unwanted field?

**2a and 2b · [PC-015017](https://openrsi.foundation/openrsi-physics/commons/p/PC-015017/) and OW-26/27.** Observers 19 and 40 compare two clock transitions exposed to the same field on each arm of an interferometer. With a calibrated sensitivity ratio of one half, three simultaneous transitions cancel that field at every instant. With only two, swapping levels can cancel a constant field. We give the least possible error from drift for a fixed number of swaps, and identify the local receipts on which switches could be triggered.

[Exact controls](detuning.py) · [Receipt replay](pulse_dates.py) · [Six scans](SIX_SCANS.md) · [Eight scans](CONTRAST_ONLY.md) · [Two phase readings](FRINGE.md)

[Qian's argument, sections 4 and 5](https://github.com/QingyunQian/OpenProblemHunter/blob/ae714becfe3a21eb1970bd3345fb0b6c653f5ff4/problems/gravitation/PC-015017-clock-visibility-rigidity/submission/solution.md) identifies the danger. A frequency shift that follows height and hold duration can imitate the redshift even after reversal. The [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/16888) leaves the physical measurement open. Our test adds a restriction on the field that can be checked separately. Combining transitions to reduce systematic shifts has precedents in [synthetic frequencies](https://arxiv.org/abs/1103.0760) and [atomic combination clocks](https://arxiv.org/abs/1709.01247).

## A control that needs no timed swaps

Use two kinds of co-moving two-level systems with additive diagonal angular frequencies $\omega_1+rE$ and $\omega_2+E$ per unit local proper time. Calibrate $0\le r\lt 1$ and the two gaps independently. E is one unwanted contribution in angular frequency units. It can differ on the two arms. Require the same E for all constituents on a given arm at the same proper time. Transport and relative phases of the preparation and readout need separate controls.

For $r=p/q$ in lowest terms, use q copies of the first transition and p of the second. Compare the branch with just the first group excited with that having just the second group excited. Prepare their balanced coherent superposition and split the spatial path. The logical angular frequency on either arm is

```math
q(\omega_1+rE)-p(\omega_2+E)=q\omega_1-p\omega_2.
```

Use a nonzero result. These are the fewest constituents for exact cancellation by two product branches with different excitation counts. Their integer differences must be a nonzero multiple of $(q,-p)$. For $r=1/2$ the branches are 110 and 001. A gap change along the same direction as the field response would cancel too. Test the gap without the field.

Consequently a stationary proper hold t at 40 with ratio x gives the logical phase difference $(2\omega_1-\omega_2)(x-1)t$ for this example. A term common to the three preparations can absorb the part proportional to $-t$. Use the [normalized fringe](FRINGE.md#a-quantum-prediction-with-one-scan-withheld) or [ordinary contrasts](SIX_SCANS.md). These conclusions concern the **relative** phase. A fluctuating scalar phase between spatial arms can erase the whole fringe. Require stable external overlap and phase, or a suitable phase reference recorded on each shot, and measure a matched reference with the same losses.

A product of separate mean phase readings need not work. In turns let the field phases be $j/4,j/4,j/2$ for uniform j from 0 to 3. The joint phase formed by adding the first two and subtracting the third is zero on every shot. The individual complex means vanish. A shared field exposure or an equivalent joint record matters.

**Control.** Vary an independently monitored field at fixed geometry. A lone pair 10 and 01 without pulses acquires a shift $-E/2$ per time, while the triple cancels it. A ratio error $\delta r$ leaves $2\delta r E$ on the triple. Without an exposure bound even an arbitrarily small ratio error can then imitate a redshift. Differences in the fields seen by the constituents, other shifts, noncommuting couplings and back reaction require independent limits. This experiment cannot exclude arbitrary differential detuning.

## With only two transitions

Use the branches 10 and 01. On one arm write T for its proper hold. Let u and v take values $+1,-1$ according as the corresponding transition has been swapped an even or odd number of times. Allow at most k distinct internal change dates, including changes of both signs together. Fix the schedule independently of the unknown field before taking the worst case. Use ideal instantaneous swaps. Restore the encoding at the end and control the phases of the pulses. Endpoint operations are free in this count. Define

```math
U=\int_0^T u\,dt,\quad D(t)=\int_0^t(ru-v)\,ds,\quad H=\max_t|D(t)|,\quad \Omega=\omega_1-r\omega_2.
```

The accumulated relative phase is $\Omega U+\omega_2 D(T)+\int_0^T E dD$. Cancel every constant field exactly by requiring $D(T)=0$. Then the retained phase is $\Omega U$ in the absence of drift. Require $\Omega U\ne0$. For a bound V on the total variation of E, the greatest absolute phase error is **VH**. Integration by parts gives $-\int D dE$. A step of size V at a maximum of $|D|$ attains the bound.

**Sharp tradeoff.** For $k\ge1$ the least possible worst error per absolute retained phase on that arm is

```math
\frac{V(1-r^2)}{2k|\Omega|}.
```

Indeed D has at most $k+1$ linear pieces. Its first and last excursions cost at most H each and the intervening ones at most $2H$ each. For signs $|ru-v|=|u-rv|$. Therefore

```math
2kH\ \ge\ \int_0^T |ru-v|\,dt =\int_0^T |u-rv|\,dt \ \ge\ \left|\int_0^T(u-rv)\,dt\right| =(1-r^2)|U|.
```

Take $u=1$ and alternate v starting positive. Let $h=T(1-r^2)/(2k)$. Run D from zero to $-h$, alternate extrema and return to zero. Each distance h or $2h$ takes that distance divided by $1-r$ when v is positive and by $1+r$ when negative. The total distance in each direction is kh, so the durations sum to T. This attains the bound with full response. It concerns phase on one arm. Fractional precision on a small difference between two large phases can be much worse.

Apply the construction separately on the arms with respective holds $x t,t$. The two absolute error bounds add and independent steps can attain that sum B. In an ideal stable scan the normalized squared contrast changes by at most $\sin(\min(B,\pi)/2)\le B/2$ from the phase error, by the cosine difference formula. For the five-factor [complex comparison](FRINGE.md) include the errors for a and c at the short hold and b and c at the long hold. Add at most B per affected complex factor, including the reserved reading, by telescoping unit phasors. This assumes stable phase across a quadrature pair. Include independent errors in reference contrast, timing, offsets and readout. An ensemble with lost coherence requires its own model.

## Where 19 and 40 can trigger the pulses

Use the seven [bounded Level 202 histories](SEVEN.md) at opening 1486, command, shift and route zero, thresholds 113 and 118. Test each priority separately. Count only receipts after the agreed cut. The following entries are the recorded **absolute** remote counts.

| Receipts per purchase at 40 | At receipt 15 of 19 | At receipt 16 of 40 |
|---:|---:|---:|
| 150 | 135 | 132 |
| 147 | 132 | 135 |
| 144 | 129 | 141 |

Within this menu either endpoint can identify the count class at the indicated receipt. Rows 1 and 2 agree through the preceding receipt at each endpoint. Rows 1 and 6 first differ at receipts 12 and 10 respectively, even though all 396 signed postings of purchase one agree at 19 and the first 288 agree at 40. The local dates for the following test need no grant announcement after the cut. Use $N=198$ at 19 and the decoded count at 40. Trigger on receipts $(2+j)N$ for $j=0,\ldots,100$. The [reader](pulse_dates.py) uses only the local incoming sequence. The last receipts of purchases 2 and 102 give **100** complete intervals. There are only 103 intervals between corresponding receipts of all 104 purchases.

**Can equal windows respect the marks?** Yes. A retrospective construction gives all three classes the same period in comparison units. Within one purchase give each receipt a node labelled by station, ordinal and count class. Merge the classes through receipt 15 at 19 and 16 at 40, inclusive. Merge all terminal receipts into one node. Impose local order and each transfer from a marked receipt within the purchase to the receipt that carries it. Take the union over all seven histories and all 104 purchases within each priority. Both graphs admit a strict ordering of 968 nodes ending at the merged terminal. Repeat the ordered list. Marks referring back across the cut are earlier by construction. Thus even both last receipts can have the same assigned date. Changing the size of **each** ordered period independently also preserves every comparison. The order leaves equality of duration open. The assignments constrain the endpoint records only and supply no synchronization measurement.

There is a reason to decode the count. With one pair of ordinal tables in common units and the same alignment for every trial, a later purchase on the 150 branch requires receipt 148 of 40 before 194 of 19. On the 147 branch receipt 194 of 19 precedes 147 of 40. Since 147 precedes 148 on the first branch, these constraints contradict fixed dates for the same ordinals.

## How many changes on this grid?

Assume equal proper duration for each window on the given arm. Take a window as the unit, $r=1/2$ and full response $|U|=T$. Then u is constant, taken positive by sign symmetry. Each window moves D by $-1/2$ or $3/2$. To finish at zero exactly one quarter of the windows must have negative v.

| Windows | Changes for H of 3/2 | Changes for H of 1 | Status of boundaries |
|---:|---:|---:|---|
| 100 | 25 | 50 | All identified locally |
| 104 | 26 | 52 | Needs an additional boundary |

These counts are minimal. The continuous optimum for $k=T/4$ has integer run lengths and gives $H=3/2$. A smaller H on the half grid must be at most one and at least one because a jump by $3/2$ must fit. At one every negative v must be isolated and internal, costing two changes apiece. Repeating the signs $+,+,-,+$ attains one. The [exact search](detuning.py) also verifies both minima by keeping the least changes to reach each cumulative value and last sign.

**A one-boundary failure.** Increase the second window by 0.01 and decrease the third by 0.01. All the ordering comparisons and the total hold can agree while the finer schedule gives $D(T)=-0.02$. With no bound on the constant field there is then no finite unwrapped phase error bound. If $|E(T)|\le M$ and the variation is at most V, the sharp field bound on any realized schedule is

```math
\left|\int E dD\right|\le M|D(T)|+VH.
```

Choose the terminal value and a jump at an extremum with the appropriate signs. Endpoint jumps are allowed, or approach the bound with interior jumps. Include the known extra gap term $\omega_2D(T)$ separately. A price based on the incoming marks can give equal repeating periods, as [one concrete calibration](MARK_PRICES.md) illustrates. The archive contains no physical pulse or field measurement. In particular it does not establish that a phase operation during a hold has negligible duration or leaves the service unchanged.

Run **python3 -IBS pulse_dates.py** and **python3 -IBS detuning.py** for both priorities, the two continuous and discrete controls and the unequal-window example.
