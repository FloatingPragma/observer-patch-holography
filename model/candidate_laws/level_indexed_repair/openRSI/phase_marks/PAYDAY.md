# Can two local payment clocks agree on the echo?

**2a and 2b · Clock control for [PERIOD](PERIOD.md).** P has a repeat on its own book. U can check that repeat using groups of contacts. A fixed price per receipt and per issue fails a two-way test even if flight times vary.

## A period and an echo on P's own book

Use the [captured releases](../../experiments/collective_current/phase_transport/half_rate/independent_time/caught_signal.json.gz), six openings and both occupancy choices at each mounting. The [exterior comparison](../../experiments/collective_current/phase_transport/half_rate/independent_time/OUTER_PAYERS.md) names P, U and P's other neighbours A and B. Uppercase means an issue to a neighbour and lowercase a receipt from it. Match payments by direction and ordinal. Set

- $s_k$ to P's issue number $k$ to U, $u_k$ to its receipt at U,
- $v_k$ to U's next issue to P, $r_k$ to its receipt at P.

In each repeated interval $v_k$ is U's issue number $k+1$ to P and
$s_k\prec u_k\prec v_k\prec r_k\prec s_{k+1}$.
The word at P on $(s_k,s_{k+1}]$ is `bAuaBU` or `bAauBU` according to priority $q=0,1$. Thus $s_k$ is P's entry $6k-2$ after $3k-1$ receipts. **Any fixed additive prices by signed contact at P** give a common period $T$. The echo $D$ from $s_k$ to $r_k$ takes $3+q$ entries or $2+q$ receipts.

| Last P before the first different interval from P5 | Level 202 first patch | Level 202 second patch | Level 5 |
|---|---:|---:|---:|
| Occupied, all openings | 31 | 32 | 15 |
| Blank on 1, 12, 3 | 16 | 16 | 11 |
| Blank on 54, 71, 84 | 17 | 17 | 11 |

These windows use a local comparison at P. The detector in PERIOD samples at **U**. The transfer needs its own test.

## Two successive returns put a limit on clocks

On occupied Level 202 take $k=5$ for 1 and 12, $k=6$ for 54, 71 and 84. At U, C and S name the other two neighbours.

| $q$ | $(u_k,u_{k+1}]$ | $(u_{k+1},u_{k+2}]$ | $(u_k,v_k]$ | $(u_{k+1},v_{k+1}]$ |
|---|---|---|---|---|
| 0 | `CScsPCp` | `SsPcp` | `CScsP` | `SsP` |
| 1 | `cCSscPCp` | `SsPp` | `cCSscP` | `SsP` |

**Arbitrary variable flights.** Allow an unknown constant rate and offset between the clocks. Each observer separately prices receipts and issues by two nonnegative constants, with positive period. Even allowing a common date for an entire outgoing burst at each observer, this fails. Positive flight times imply
$$
\frac{v_k-u_k}{u_{k+2}-u_k}
<
\frac{r_k-s_k}{s_{k+2}-s_k}.
$$
Indeed the left numerator is strictly smaller in comparable units and its remaining interval $u_{k+2}-v_k$ strictly larger. At each observer the receipt fraction is $(2+q)/6$. The issue fractions at U and P are $3/6$ and $1/6$ respectively, or $2/4$ and $1/4$ for bursts. Each full ratio is a weighted average of its two fractions. The strict inequality is impossible. A coarse counter with unmeasured times within ticks escapes this exact stamping test.

**A timing comparison without a constant rate.** Apply the [first-light argument](ECHO.md#a-comparison-that-needs-no-affine-clock-relation) using $s_k,r_k,s_{k+2}$ at P. First arrivals at U of the two endpoint pilots must precede or coincide with the registered payments. The middle pilot must arrive strictly after U sends the reply. Thus if the ratios above are $\theta$ on the left and $\lambda$ on the right, the first secant of U arrival date against P emission date divided by the second must exceed
$
 \frac{\theta(1-\lambda)}{(1-\theta)\lambda}.
$
The ratio must exceed one even when the two fractions are equal. For one tick per signed entry they are $5/12,3/12$ at priority 0 and $6/12,4/12$ at priority 1. The required factors exceed **15/7 and 2**, respectively. A constant frequency ratio fails, as does any convex first-arrival map. The tests require no energy assignment to the jobs. They still require identified pilots and a calibration of the local marks.

**Arbitrary positive prices by neighbour and sign.** Write $w_X$ for U's price of contact $X$. Under fixed rate comparison, express both clocks in common units. The forward lags $f_j=u_j-s_j$ satisfy
$$
2f_{k+1}-f_k-f_{k+2}=2(w_C+q w_c).
$$
Their range is at least $w_C+q w_c$. The combined outward and return lag $D-(v_j-u_j)$ differs between the two trials by $w_C+(1+q)w_c$ in magnitude. Pricing each outgoing burst as one job cancels the $w_C$ terms. The combined lag still changes for either priority. Pricing each intake as one event while pricing issues separately retains the $w_C$ terms.

## A surviving calibration and a control

Use one mark per maximal incoming or outgoing group. Advance $a$ to each intake and $b$ to each burst, with the same positive prices at both observers. Over the table the period is $2(a+b)$, P's echo takes $2a+b$, and U's turnaround takes $a+2b$. Thus the sum of both flights is $a-b$. The comparison requires **intakes to cost more than bursts** in this family.

Take $a=3$ and $b=1$. Set the phase of a group containing a P–U contact at that contact. Keep the other entries in their recorded order at offsets of $1/16$ per position from it. For an unmarked group use the first entry. With $s_5=0$ and $u_5=1$ as relative origins, the [replay](payday.py) finds throughout the table
$$
s_{j+1}-s_j=u_{j+1}-u_j=8, \quad
r_j-s_j=7, \quad v_j-u_j=5.
$$
Both flights take one unit. The assigned dates extend to strict local order and all matched payment dependencies on the 19 retained release books in each arm (910,764 entries in total). Other stations' rates and flights are free. The extension follows by inserting unpriced events in causal order between pinned dates.

For even $j$, move U's entire intake containing $P_j$ a quarter unit later, keeping the other U and P group dates. All pinned orders survive. U gaps now alternate $8+1/4,8-1/4$ with unchanged P periods and echoes. This control relaxes the fixed intake step.

The two fits show exactly what an independent U clock must check. Compare successive $u_j$ intervals in the detector's own clock, or establish a repeated forward lag and constant rate comparison. The echo alone times both flights plus U's response. It leaves the one-way split open. Neither the duration in seconds nor the identification of a group phase with a physical detector time follows from the books.

## The next reading past the exterior comparison

On occupied opening 54 let U report 1 if C paid in the intake containing $P_j$. On each of the four Level 202 mountings, the word from P5 through P21 is `01010101111111111`. Its least period is 17. Under **equal spacings at U** and the [passive detector assumptions](PERIOD.md), a 17-dimensional fit must repeat the initial bit 0 at P22. The first 17 supports span orthogonal rays and the next support is orthogonal to the last 16. Continued quiet intakes predict 1 instead.

**Observed on the archive.** All four give 1 and the least period increases to 18. We recorded the forecasts before extending this comparison, after other readings on the same archive were known. This is a retrospective control. P's own repeat continues past P22. The exterior path used in PERIOD had stopped at P21. The surviving clocks above show why the new exclusion depends on the duration premise.

As a control on occupied opening 3, U records only ones followed by two zeros over the local P window. The least period equals the full length, 27 and 28 on the two Level 202 patches and 11 on Level 5. A steady exterior sender can frame a changing readout at U. The grouped calendars used here are order witnesses. They do not impose the [additional minimum energy requirement](HISTORY.md) on the purchase tests.

Run `python3 -IBS payday.py` beside PERIOD.
