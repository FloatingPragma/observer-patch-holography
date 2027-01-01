# The same receipt counter at both ends

**2a and 2b · [Four readers](../../experiments/tidal_shape/reply_area/four/README.md) · [Exact replay](phase_cuts.py).** Give U and W the same reporting rule. Each reports its own receipt count modulo nine. At W this distinguishes precisely the eight pairs of last doors at W and D. At U it distinguishes nine classes. **Two placements with U at A rule out a common entropy-to-area gain even with arbitrary real redistributions** in the [exterior variation](../../experiments/tidal_shape/reply_area/endpoints/README.md#fixed-volume-derivative). Other placements admit a fitted gain. Five visits to one phase at U determine which occurs.

## What is already known at the cut?

Use the 5,400-unit openings at Level 2 and bounded Level 202. For each P entrance on A's receipt clock, use the completed preceding trips, excluding this new receipt. Match local issues to receipts by ordinal. The separation check matters. Each reader A, B, C, D has paid exactly once per receipt on the completed trips. [Two prior receipts](MARKS.md) give W the return bit. The comparison aligns their records retrospectively. C has no assumed announcement of A's new entrance.

Three questions give different entropies.

* What does an endpoint learn about **its own last door** from being told it? Nothing if it retains its signed book. Even its earlier receipt count $k$ and the first observed outgoing slot $s$ suffice. The last slot is $s+k-1$ modulo three. That conditional entropy and its slope vanish on this support.
* What if the entire local prefix is reported to a reader without prior information about the sampled entrance? At A the 55 prefixes in a tour are distinct and equiprobable. The first entropy derivative is zero for every normalized variation on them. This alone excludes stationarity with a nonzero gain and a changing section at A.
* Below, score just the report $k\bmod 9$ over the 55 entrances, separately at each end. This retains the door and some local history. The phase unit is **one receipt at that reader**, with counts starting at opening. No clock conversion or elapsed time is involved. The report is a choice of what to count as information.

## Why nine?

In each matched tour A receives 63 payments if U is A and 72 if W is A. C receives nine either way. Nine is the largest common modulus returning both counters to their starting readings each tour. On all twelve records the quadruples at entrances 82–136 recur in order at 137–191, with those same count increments at every matched cut. Thus the phases repeat for each quadruple.

One complete turn at W pays D once. D receives only from W. At fixed opening, advancing W's receipt count by three leaves W's door unchanged and advances D's door by one. Hence the pair identifies W's phase and conversely, with labels calibrated within the preparation. This equality of partitions does not identify an unannounced change of collector names.

| Report | Sizes of the classes on every tour |
|---|---|
| W phase | Five of size 8 and three of size 5 |
| U phase when U last paid B | 4, 4, 5 |
| U phase when U used either exit | Six of size 7 |

For U's size-five class, inspect the exterior flags $X$ for U using its spare and $Z$ for W paying D. Two visits have $XZ=01$, one for each D collector. The other three have $XZ=00$. Record their counts $m$ in order of D paying W, the lower numbered collector or the higher numbered collector.

| C site | U is A | U is C |
|---|---|---|
| 33 | (1,1,1) | (1,0,2) |
| 5 | (0,1,2) | (2,1,0) |
| 138 | (1,1,1) | (0,1,2) |

Both intake priorities and both tours give this table. These are measured counts. No change in their rates was measured.

## What do these counts force under reweighting?

Use one multiplier per exterior pattern, equal on all its completions. Normalize their total over the 55 visits to 55. Hold the [work volume and Gram conditions](../../experiments/tidal_shape/reply_area/endpoints/README.md#fixed-volume-derivative) fixed in the specified sense, with $a=p_{bw}/\Delta$, $\Delta=3/55$ and $(3a-1)(3c-1)=56$. At $a=3$ the class sums force the multiplier derivatives per unit $a$ to be

$$
 X-\tfrac{21}{16}Z + d_{\rm pattern},
 \qquad \sum_{\text{patterns in each } XZ} d_{\rm pattern}=0 .
$$

Indeed the symmetric multipliers $(a-2)^X[3(c-2)/2]^Z$ give the required class sums. The six independent redistributions exhaust the remaining freedom. Write $d$ for the three deviations in class 00 ordered as in the table, and $q=m\cdot d$.

At U the total count paying B has derivative $-21/4$. Its size-five phase has derivative $-21/8+q$ because the two 01 terms include both collectors. This fixes the derivatives grouped by class size. At W use the [joint-door result](CONDITIONAL.md#the-one-rate-that-would-fit-this-conditional-reading). With entropy in nats,

$$
 55H'_U=-B_0-q\ln(5/4),\qquad
 B_0=\tfrac{21}{8}\ln(49/20),\qquad
 55H'_W=F=6\ln(8/5).
$$

For section derivatives $A'_W=-rA'_U$, $r=21\sqrt2/32$, $A'_U>0$, stationarity $H'_i+\eta A'_i=0$ at both ends with one positive gain requires and suffices that

$$
 q=\frac{F/r-B_0}{\ln(5/4)} \in (3.0757386,3.0757387).
$$

When $m=(1,1,1)$ the sum rule forces $q=0$. Even optimizing the gain leaves a sharp error in nats per unit $a$,

$$
 \min_{\eta>0}\max_i |H'_i+\eta A'_i|
 = \frac{F-rB_0}{55(1+r)}
 \in (0.006006629,0.006006630).
$$

The weighted sum of the two residuals with weights $r,1$ cancels the gain. Equality occurs when the residuals tie. At site 5 the two $m$ vectors sum to $(2,2,2)$. If the same $d$ transfers with the stated door numbering, the two $q$ values are opposites. At least one incurs this error or more.

For each other entry taken alone, $d=(0,s,-s)$ can give any $q$ because the two collector counts differ. Add $(a-3)d$ inside 00 to the symmetric multipliers. These remain positive sufficiently near 3 and preserve even the rate of D paying W. Fitting $s$ supplies no physical response. A discriminating experiment would vary $a$ independently at fixed work volume, check the pattern and geometry assumptions, and measure the rate of U's size-five phase. Identifying the information and proper area of a physical section remains open.

Run `python3 -IBS phase_cuts.py` here to check the archive, all six redistribution directions and the numerical bounds.
