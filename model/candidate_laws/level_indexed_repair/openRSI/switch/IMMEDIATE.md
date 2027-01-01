# One rare turn at 12 links two clocks

**2a and 2b · [B after 18's receipt 57](GAPS.md#the-record), bounded Level 202, seed 1477, q97.** Observer 12 once hears 25 and immediately pays 5. The wait on that turn, compared with the wait after hearing 27 and paying 5, would determine **six receipt intervals at 12**. Two further waits would separate all [three consecutive issue gaps](../../experiments/tidal_shape/loops/ROTATION.md) whose sum the other clocks can already predict.

The books identify every required event. The waits are still unmeasured. A [receipt clock](../../SPEC.md) has no tick between a receipt and the next issue. This calculation identifies a comparison for a finer clock and tests whether an exterior comparison could replace it.

## Which local waits?

Use $X=27$, $Y=12$, $Z=25$, $U=5$. A wait $w_j$ starts on Y's receipt $j$ and ends at its very next entry, required here to be an issue. Each matched launch is identified by the directed payment ordinal. For compactness write $X^-_n$ for the date of the specified issue from X to Y after receipt $n$ at X, and $X^+_n$ for the date of receipt $n$ at X. Use analogous notation for the others. A minus sign in the superscript denotes an issue. Neither the date nor the physical duration is the ordinal.

| Y receipt | Launch received | Destination and receipt of Y's next issue | Where the following issue arrives if consecutive |
|---|---|---|---|
| 226 | $X^-_{176}$ | $U^+_{225}$ | $Z^+_{159}$ |
| 228 | $Z^-_{159}$ | $X^+_{177}$ | $U^+_{227}$ |
| 230 | $X^-_{179}$ | $Z^+_{161}$ | $X^+_{180}$ |
| 231 | $Z^-_{162}$ | $U^+_{230}$ | No second issue |

Use comparable durations on the named clocks. Each directed flight time repeats on its own link. Opposite directions can take different times. The proof uses only differences within the same book. No handling delay is assumed to repeat.

## The six intervals

The issues from Y to U at 226 and 231 are separated by $U^+_{230}-U^+_{225}$. To get from Y's receipt 226 to receipt 231, add the first wait and remove the second. Now subtract the span from Y228 to Y231 using the two launches at Z. This gives

$$
 h=Y^+_{228}-Y^+_{226}
   =(U^+_{230}-U^+_{225})-(Z^-_{162}-Z^-_{159})+w_{226}-w_{231}.
$$

Thus an independent equality test on the two waits could suffice without a unit transfer from Y if the waits are equal. For unequal waits the required quantity is their signed difference in the exterior unit.

For each row below the target interval is
$$
 Y^+_k-Y^+_j=h+(Z^-_t-Z^-_{159})-(X^-_s-X^-_{176}).
$$

| Y receives at $j,k$ | X launch after $s$ | Z launch after $t$ |
|---|---:|---:|
| 226, 228 | 176 | 159 |
| 244, 245 | 194 | 175 |
| 247, 248 | 198 | 177 |
| 250, 251 | 201 | 181 |
| 253, 254 | 203 | 183 |
| 256, 257 | 206 | 186 |

The right side uses the earlier wait contrast throughout. In particular the last five target intervals need no further measurements of Y's clock.

## Separate the three gaps

Let $a,b,c$ be the gaps between Y's two issues after 226, 228 and 230, respectively. Use the first issue after each receipt as a reference. Put $d=X^-_{179}-X^-_{176}=Y^+_{230}-Y^+_{226}$. Comparing deliveries to the same destination gives

$$
\begin{aligned}
 a &= d + w_{230}-w_{226}-(Z^+_{161}-Z^+_{159}),\\
 b &= (U^+_{227}-U^+_{225})-h+w_{226}-w_{228},\\
 c &= (X^+_{180}-X^+_{177})+h+w_{228}-d-w_{230}.
\end{aligned}
$$

Adding gives exactly the [three-receiver sum](../../experiments/tidal_shape/loops/ROTATION.md). The four waits enter only through differences. If only $c$ is needed, one comparison of the totals $w_{226}+w_{228}$ and $w_{231}+w_{230}$ supplies its entire missing correction. The date of neither second issue at Y enters that comparison.

In fact substitute the formula for $h$ to obtain
$$
 b=(Z^-_{162}-Z^-_{159})-(U^+_{230}-U^+_{227})+w_{231}-w_{228}.
$$
The two contrasts for $a$ and $b$ each compare waits after hearing the same payer. If those two equalities hold independently, all three issue gaps follow without knowing Y's clock unit. The six receipt spans still need the separate comparison between payers.

A wait error changes the corresponding formula by its signed coefficient. For example a bound $\epsilon$ per wait adds at most $2\epsilon$ to each receipt interval and $4\epsilon$ to $c$. Add the exterior interval and rate errors, and the possible change of flight time on each matched pair if repeatability is approximate.

## Can another immediate wait substitute?

Consider **only** adding individual receipt-to-next-issue durations at Y to all the dated exterior books. The 48 eligible turns in the full continuation fall into just five classes.

| Incoming peer | Outgoing peer | Occurrences |
|---|---|---:|
| X | U | 31 |
| Z | U | 1 |
| Z | X | 6 |
| X | Z | 6 |
| U | U | 4 |

Take one vertex for each incoming class $I_v$ at Y and one for each outgoing class $O_v$. Repeatable flights let exterior observers recover all differences **within** a vertex. Each measured wait joins two vertices and fixes their relative dates. Gaps can be transferred along any connected path. In this record the whole graph is a tree. The relevant path reads
$$
 O_Z\longleftrightarrow I_X\longleftrightarrow O_U\longleftrightarrow I_Z\longleftrightarrow O_X,
$$
with $I_U$ also joined to $O_U$. The middle two edges suffice for the six receipt intervals. All four edges of the displayed path are needed for $c$. Different occurrences of the same edge can substitute after transferring the endpoint dates. The turn at 231 has no substitute.

For necessity translate every event of one connected component at Y by the same small amount. Increase the duration of a flight ending at a shifted incoming class by this amount and decrease the duration of a flight starting at a shifted outgoing class by it. Each directed duration stays constant over its occurrences. All exterior dates and all measured waits stay fixed. On a finite strictly ordered realization with positive travel times a sufficiently small shift of either sign preserves every inequality. It changes the difference between any two disconnected vertices. This proof allows independently varying opposite travel times. Extra reciprocity or calibrated handling constraints require a separate test.

The [replay](immediate.py) uses the [241-book construction](../../experiments/tidal_shape/loops/bypass.py). It checks 4,817 directed matches, all five classes, and 64 independent choices of shifting each vertex by zero or one. With the original artificial times, all 48 waits are four, the six intervals are 28, 24, 24, 36, 32 and 32, and the three gaps are four each. There is a shifted realization in which **47 of 48 waits and every exterior date stay fixed**. Only the wait at 231 changes. All six intervals and $c$ change by one in magnitude. Those dates test the inference. They are not measured durations on the reference law.

**Sharp range in the control.** Fix the other 47 waits. Translate all Y receipts from Z and all Y issues to X by $e$. The minimum local spacing and every incident travel duration started at four. Every $-4<e<4$ therefore works. The exceptional wait is $4-e$, all six intervals rise by $e$, and the gaps become $(4,4-e,4+e)$. Conversely the formulas force precisely those changes with $e=4-w_{231}$. Positivity of the last two gaps excludes both endpoints and everything beyond. The range applies to these artificial dates under the directed travel assumption.

**Even known issue gaps can leave the six intervals open.** Hold the exterior dates fixed and withhold all Y waits. Each incoming class can translate as a whole. Write $d_*$ for the shift of receipts from Z relative to those from X. This adds $d_*$ to all six intervals. The synthetic control admits exactly
$$
 -12<d_*<4
$$
even with $a=b=c=4$. For the upper bound Y hears Z at 155 and X at 156, separated by four in the control. For the lower bound Y hears X at 230, pays Z, Z receives at 161, later issues after 162, and Y hears Z at 231. Positive flights and local order imply
$$
 28+d_*=Y^+_{231}-Y^+_{230}>Z^-_{162}-Z^+_{161}=16 .
$$
No shared origin is needed. For positive shifts translate Z receipts at Y alone. For $d_*=-3s$ with $0<s<4$, shift Y receipts from Z by $-s$, those from X by $2s$, and all Y issues by $s$. The replay checks weak order and nonnegative flight durations at the endpoints. Strict feasibility follows by interpolation from the original dates. Thus the issue measurements alone need a further assumption, such as controlling the [loop asymmetry](BYPASS.md), to infer the receipt intervals.

Run **python3 -IBS immediate.py** in this directory. The first open physical premise is a calibrated contrast on the two waits or a separate observation tying the incoming peers together. The [earlier receipt comparison](../../experiments/tidal_shape/loops/ANCHOR.md) and [loop route](BYPASS.md) give other ways to test that calibration.
