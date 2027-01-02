# Which news must a clock at 8 use by its third receipt?

**2a and 2b · Clock comparison on opening 1486.** With simultaneous starts in the proposed stationary description, the [eleven square-root calibrations](SCAN.md#one-power-of-the-count-for-eight-observers) require a distinction at 8, 23 or 38. If 23 and 38 use only their signed histories, the **third receipt at 8 must be dated over 7.8% later** on the zero purchase at 3 than on the 104 purchase there. Its signed history is identical. A single bit from 40, already delivered by the second receipt, suffices to make all eight clocks compatible with the payment order.

The conclusion changes with the synchronization. Allow just one shifted origin and no such distinction at 8 is needed. Both constructions assign dates strictly after each matched issue, with arbitrary positive travel times and waits allowed. Neither establishes an elapsed time for a payment.

[Signed books and endpoint marks](fronts.json.gz) · [Exact replay](boundaries.py) · [Earlier endpoint construction](FRONTS.md#what-remains-possible) · [Different panel with a bit at 19](PREFIXES.md)

## What is being timed?

Use the first cleared exposure on command, shift and route zero, thresholds 113 and 118, at each priority. Purchase $104j$ units at 3 and the remaining $104(10-j)$ at 10, for $j=0,\ldots,10$. The eight sites are 19, 8, 21, 38, 23, 10, 3 and 40. A signed history records the peers in order, distinguishing issue, receipt and collection. Use the order in each book and match every payment by directed ordinal. Brackets below count **receipts** from the agreed local start.

Assume an exposure lasts $k_u\sqrt{N_u(j)}$ in station u's units, with positive fixed gain $k_u$ and receipt count N. For an entry let $t_u$ be its elapsed time from the local start divided by $k_u$. **The simultaneous-start hypothesis is additional.** It says the starts coincide in the stationary comparison used for this exposure. With stationary rates and common exposure length, the entry then falls at fraction $t_u/\sqrt{N_u(j)}$ of that length. This does not follow from matching the books. No synchronization between different purchases is used.

Ask for one elapsed reading whenever the local prefix agrees. Permit both donors their private grant records, and allow 19 and 40 their archived incoming clock marks. Neither donor needs to reuse a date across different purchases. Initially 8, 21, 38 and 23 use their own signed prefixes alone. Later we add one bit at 8. In every case use separate closing boundaries after all postings.

## Four paths force the distinction

On each priority use $A=8[3]$, $B=23[5]$, $C=38[3]$ on ordinary priority or $38[2]$ on reversed priority, and $D=23[8]$. These are signed posting numbers 5, 9, 4 or 3, and 14 respectively. The replay verifies each path by payments and local order.

| j | Ordered receipts | Via | Squared clock factor, destination count over origin count |
|---:|---|---|---:|
| 0 | D before A | 10, 3 | 288/648 |
| 1 | A before B | 3, 10 | 612/324 |
| 9 | B before C | direct payment | 198/324 |
| 1 | C before D | direct payment | 612/270 |

At each switch, the complete signed prefix of that station agrees across the two rows. In particular 8 has received from 3, paid 19, received from 3, paid 21 and received from 3. No comparison transfers a donor time. For an ordered path, the destination date exceeds the origin date times the square root of the displayed factor. Transfer the dates of B, C and D across rows. Multiplication gives

```math
 t_A(0)>\rho\,t_A(1),\qquad
 \rho=\sqrt{\frac{288}{648}\frac{612}{324}\frac{198}{324}\frac{612}{270}}
 =\sqrt{12716/10935}>1.078 .
```

Thus a clock at 8 using only that prefix cannot work, even with a complete memory of it. If 8 alone gets a new reading, it needs that distinction by its third receipt. If 23 or 38 also uses other delivered records, the transfers at B, C or D need rechecking. The proof concerns this choice of information at the observers.

## One bit delivered in time

At the third receipt at 8, ask **has a mark from 40 above its opening count 122 arrived?** The answer is yes exactly at $j=0$ in this panel. It is already the same answer at receipt two. In order, the first three latest marks above the cut, after subtracting 122 and flooring at zero, are $(0,1,1)$ at $j=0$ and $(0,0,0)$ elsewhere. The [transfer rule](../../../SPEC.md) takes the maximum of the payer's and receiver's known marks. The reader propagates both designated marks along the archived payments and checks the two endpoint histories against the native records. The intermediate bit at 8 is **inferred from those payments**. The [follow-up](EARLY.md) reads the mark directly at 8. The [enlarged panel](SMALL.md) tests whether one mark still suffices.

With this one distinction added to the prefix at receipt three, use simultaneous starts again. One table of dates now works for all eleven purchases and **both priorities together**. It identifies 108,736 distinct prefixes. It preserves all local orders and all 59,488 matched payments across the 22 records. The timing law can be looked up locally on this panel. The lookup was fitted to the panel.

## An origin shift as a control

Remove the extra bit. Delay only the origin of 8 on $j=0$, keeping its duration unchanged. Express this shift as $\delta$ in the same gain-divided units as $t_A$. The common fraction for an entry at that station becomes $(t_8+\delta)/\sqrt{288}$. The four comparisons require

```math
 \delta>(\rho-1)t_A
```

if the two readings of A agree. The replay exhibits a fit with this one offset and 108,731 prefixes. Both the start and the end at this station move. It therefore tests a description permitting different starting phases, with the same rates and exposure lengths. The phase is a fitted parameter unavailable from the signed prefix. It is not a direct measurement of a delay.

## How the two fits are checked

Merge equal local prefixes, starting separately for each station and each distinct private grant at that station. Retain a link for every local step and every issue to receipt. For a date use $t=T/10^{16}$ with positive integer T. In the offset control only, add 10,000 to the numerator at 8 on $j=0$ when comparing between sites. For an arc from u to v, let r and z be the respective additions. The smallest integer at v giving strict order is

```math
 1-z+\left\lfloor\sqrt{(T_u+r)^2 N_v/N_u}\right\rfloor .
```

For a local step use equal counts and zero additions. Start at one and raise dates to these lower bounds. Work along the graph, iterating within each group of mutually reachable prefixes. The replay terminates and verifies every strict inequality separately by squaring. Every posting precedes every closing boundary. Rescaling the posting dates and the fitted offset together by a smaller common factor would preserve the test, so the size of the fitted offset has no absolute meaning.

**Why keep the boundaries separate?** At every setting the last issue at 23 pays the last receipt at 38. Each last receipt in turn precedes its own last issue down the chain $38\to21\to8\to3\to10$. A simultaneous end at every last receipt is impossible, as is a simultaneous end at every last posting. In both fits the 153 distinct finishing prefixes never occur as continuing prefixes. Each determines its own total count. The local lookup can recognize completion and reserve the remaining duration for a final wait. This provides no independent reason for the waits or synchronization. [Overlapping exposures](WINDOWS.md) impose different requirements.

Run **python3 -IBS boundaries.py** here. These are order tests on the indicated stationary calibration. The clock gains, alignment and physical timing of a signal or a released probe remain to be tested.
