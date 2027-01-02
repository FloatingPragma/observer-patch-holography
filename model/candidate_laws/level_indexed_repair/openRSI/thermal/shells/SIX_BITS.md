# Remember six advances to set the next interval

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** One local rule fits the **absolute square-root periods**, every carried comparison at 19 and 40 and all 103 clearance orders in each of the [seven preparations](SEVEN_PLAN.md). Each observer sets the next duration before the next mark arrives. A table using phase and at most five preceding binary advances cannot do this. Six suffice. The numbers in the table were fitted to these records with the target periods supplied. They establish consistency on this menu. They do not select the physical clock.

[Signed archive](seven.json.gz) · [Exact check](six_bits.py) · [Earlier midpoint test](WHOLE_HOLD.md) · [Independent comparison at receipt 7](RELAY_DATES.md#one-test-inside-a-purchase-at-40)

## The reading that separates the clocks

Use command, shift and route zero, thresholds 113 and 118. Use each priority separately. Count local receipts from first clearance. On rows 4 and 7 observer 40 sees identical marks through receipt 6 and a different mark at 7. Measure the fraction of the interval 6 to 8 that has elapsed at 7, on a separate timer protected from the incoming messages.

| Clock hypothesis | Row 4 | Row 7 |
|---|---:|---:|
| Price by phase and arriving advance, using the earlier [example](WHOLE_HOLD.md) | 37/767 | 730/767 |
| Price fixed before arrival by the rule below | 1.77% | 3.35% |

The first family at the pooled square-root ratios requires a shift above a quarter, even without the clearance comparisons. With six earlier advances the 6 to 7 interval agrees exactly and only the following gap changes. The two hypotheses make distinct local predictions without aligning origins or matching units between trials. No independent elapsed fraction is in the archive.

## A local construction

A period is the interval from the first receipt of one purchase to the first of the next. There are 104 purchases and 103 complete periods per block. Set the unit of each observer separately on row 1. The target period at 19 is one throughout, since its count stays at 198. At 40 it is $\sqrt{R/150}$ for R receipts per purchase. For the comparison only, match the two first receipts at the opening and multiply 19's durations by $\sqrt{R/150}$ to express them in 40's units. The local tables require no knowledge of R.

At 40 initialize the six bits just after receipt one to **111011**. This is a supplied common initialization. Append a one if the carried mark increases, a zero otherwise, discarding the oldest bit. The gap ending at receipt i uses the bits **through i−1**, before appending the new bit. Phase is i modulo three. Neither observer resets at a clearance. Set

$$
 y=\sqrt{147/150},\qquad z=\sqrt{144/150},\qquad
 (a,b,f,g,w,h,j)=10^{-9}(172439,5326483,11523687,9577651,4981718,13394233,19026838).
$$

Use $c=b+g-w$, $d=2b+a+2g-w-y+z$ and
$e=(z-34a-9b-6c-4d-9f-2g-3w-36h-7j)/34$.

| Ending phase | 19, any history | 40, last two 00 | 01 | 10 | 11 |
|---|---:|---:|---:|---:|---:|
| 0 | $1/66-2a$ | a | b | c | d |
| 1 | a | a | e | a | f |
| 2 | a | g | w | h | j |

**One exception.** At 40, in phase 1 with the preceding word 010111, use $f+1-2y+z$. The word occurs at that phase only on row 1, before receipt 25 of each purchase. Omitting the exception lengthens that period by over 0.0001. On these records testing the oldest, third oldest and newest bits for 001 in that phase produces the same answer. The result concerns how far back a table must look. It gives no lower bound of six bits on a general machine's storage.

## Proof and limits

For rows 1, 2 and 4 count how often each pair of phase and previous word occurs per complete period at 40. For every suffix length through five, the two outer counts sum to twice the middle count for **each** pair. This is an integer check on the carried marks. After the first purchase every such suffix comes entirely from the book. Therefore every fixed table with this information has periods in arithmetic progression, even if it assigns arbitrary positive durations. The targets violate that identity since $2y>1+z$. This also applies to tables with no memory. The exceptional word of length six has counts 1, 0, 0 and supplies exactly the missing second difference.

For sufficiency, the [reader](six_bits.py) checks that the input words repeat on each setting and sums the durations as exact linear combinations of $1,y,z$. The periods are the required ones, so the two first receipts stay aligned in the comparison. Rational enclosures of all partial sums put the last receipt at each station before either next first receipt. Each positive carried count from the current purchase names a receipt strictly earlier than the one reporting it. Both tests leave over 1/6000 in 40's units. Earlier purchases are covered by the clearance order. No controller needs to keep time.

The construction is for these two endpoint histories. It leaves an independent physical timer, the calibration of the other six observers, transfer to new preparations and light propagation open. It does not turn an assigned interval into a measurement of gravitational time dilation.

Run **python3 -IBS six_bits.py**.
