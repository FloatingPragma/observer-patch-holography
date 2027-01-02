# Two inputs calibrate a flight without transferring a wait between windows

**2a and 2b · Level 202, opening 1486.** Let 8 register light from 19 and 21. Let 21 register light from 8 and 38. When the inputs meet the tests below, the four observers can infer their three adjacent early ranges, signed longitudinal separations and registration waits. The waits can change between the early and late measurements. A separate frequency reading at 19 tests the inference on its own outgoing link. If waits vary even within a window, use the [first-light frequency sweep](SWEEP.md) with independent clock and detector calibration.

This is the **supported** branch of the [plane comparison](RADAR.md). The [free alternative](STAR.md) calls for a different clock transfer. The archives identify the signals and the report distinguishing the preparations. They do not supply these proper intervals, detector properties, frequency or stress measurements.

## Which payments to time

Use the four [signed panels](PACKETS.md) and match directed payments by ordinal. Use payments **1 and 2** in each direction for the early comparison. Use these later ordinals on the same directed links.

| Sender to receiver | Late ordinals | Nominal issue dates on the 704 three-probe settings |
|---|---|---|
| 19 to 8 | 193, 194, 195 | 768, 772, 776 |
| 8 to 19 | 97, 98, 99 | 758, 766, 774 |
| 8 to 21 | 97, 98, 99 | 754, 762, 770 |
| 21 to 8 | 49, 50, 51 | 756, 772, 788 |
| 21 to 38 | 49, 50, 51 | 748, 764, 780 |
| 38 to 21 | 49, 50, 51 | 754, 770, 786 |

For the 288 two-reading settings add 8 to these dates **except on 19 to 8**. The [replay](receiver.py) checks all six sets of contacts on all 992 settings. The three selected receipts at 19 are 97 through 99. At 38 the three from 21 are receipts 144, 147 and 150. The earlier [packet comparison](PACKETS.md) uses the issue from 21 to 38 numbered $22+s$ in the same trial. Retain the excess at 19 on its own receipt $42+2s$ as a separate reading, one on 304 settings and zero on 688. Test the source and clock predictions on each matched preparation.

In the nominal chart the first late issues are at least 157 date units beyond the marked receipt at 19. These dates locate candidate events. Check all flight windows, clock rates, direct propagation and support independently. No nominal date is used as a proper duration.

## What the two inputs measure

Use stable proper clocks, converted to common units using the early repetitions as in [RADAR](RADAR.md#putting-the-clocks-in-comparable-units). At fixed spatial coordinates let $t_i=S(u)+c_i$, $S'=1/F$, with arbitrary origins. For a direct flight define
$$
 \delta_{ij}=L_{ij}+Z_i-Z_j\ge0.
$$
Here $L_{ij}$ is the early distance and $Z_i$ the longitudinal position. Light adds $\delta_{ij}$ to $u$. In the early flat interval $F=1$. In the late interval $F'=b>0$. Use [three late transfers](TAIL_METER.md#determining-the-slope) on one contracting direction of 21 and 38 to infer $b$. Another option is an independent source prediction. On each link use the first two late pairs to fit the coefficients below. Predict the third registration on every link except the one used for $b$.

Let $e_{ij},d_{ij}$ be the nonnegative early and late registration waits. Assume each constant over the selected flights in its own window. Write $E_{ij}$ for early registration minus issue. In the tail $Y=F/b$ increases by the same amount as $u$, and $Y_i=s_i e^{bt_i}$ with $s_i=s_*e^{-bc_i}>0$. For issue $x$ and registration $y$,
$$
 E_{ij}=c_j-c_i+\delta_{ij}+e_{ij},\qquad
 e^{by}=M_{ij}e^{bx}+N_{ij},\qquad
 M_{ij}=e^{bd_{ij}}s_i/s_j,\qquad N_{ij}=e^{bd_{ij}}\delta_{ij}/s_j.
$$
Require $M>0,N\ge0$. In particular
$$
 B_{ij}:=E_{ij}-b^{-1}\log M_{ij}=\delta_{ij}+e_{ij}-d_{ij}.
$$

At one receiver $j$ take inputs from $i,k$. Require equal early waits for these two inputs and equal late waits for them. The two common values can be unrelated. This is an instrument hypothesis to test. A shared receiver alone does not establish it. If $N_{ij}\ne N_{kj}$, then
$$
 \boxed{\quad (\delta_{ij},\delta_{kj})=
 \frac{B_{ij}-B_{kj}}{N_{ij}-N_{kj}}(N_{ij},N_{kj}).\quad}
$$
Indeed the difference of the B values is the difference of the increments. The two intercepts have a common positive multiplier. Reject a nonpositive inferred multiplier. Equal intercepts require equal B values and give no scale by this comparison. Two zero intercepts identify two zero increments. Near a tie propagate the full measurement intervals.

Every positive calibrated increment determines its sender's $s_i=\delta_{ij}M_{ij}/N_{ij}$. If the two pairs of inputs specified above have unequal intercepts within each pair and all four increments are positive, every $s_i$ is now known. On any measured link recover
$$
 \delta_{ij}=s_iN_{ij}/M_{ij},\quad
 d_{ij}=b^{-1}\log(M_{ij}s_j/s_i),\quad
 e_{ij}=B_{ij}-\delta_{ij}+d_{ij}.
$$
Check nonnegativity. The half sum of opposite increments gives $L_{ij}$ and their half difference gives $Z_i-Z_j$. Require the recovered waits to obey each proposed equality and check $d_{ij}+d_{ji}=b^{-1}\log(M_{ij}M_{ji})$, which is measurable even without scale recovery. These tests do not require synchronized origins. The predicted third registration is $b^{-1}\log(M_{ij}e^{bx_3}+N_{ij})$.

## A range test through 8

One common receiver suffices for a weaker test. Even if the two channels at 8 have different waits, assume only that their **changes** from early to late agree. Then
$$
 |B_{19,8}-B_{21,8}|=|\delta_{19,8}-\delta_{21,8}|\le 2L_{19,21}
$$
by the reverse triangle inequality and the longitudinal projection bound. If the difference of changes has magnitude at most $\epsilon$, subtract $\epsilon$ from the measured left side before using it as a lower bound.

With all four increments along 19, 8, 21 recovered, use the stronger route length $R=L_{19,8}+L_{8,21}$. On the [496 three-chain comparisons](CORRIDOR.md#three-transfers-through-8), keep 8 supported at the same location. In the derivation of the endpoint inequalities replace $L$ by $R$. The two directed legs add at least $R+Z_{19}-Z_{21}$ in forward phase, with the opposite sign on return. Any handling or waiting increases the required phase. Thus regular receipt clocks in that flat comparison require $R\le P/6$ for 19's receipt period $P$. In particular $|B_{19,8}-B_{21,8}|\le P/3$ under the common-change hypothesis. The regular receipt assumption here concerns the tested early chains. A receipt number alone cannot time an issue.

The straight range is a separate quantity. Write $a=\sqrt{\delta_{19,8}\delta_{8,19}}$, $c=\sqrt{\delta_{8,21}\delta_{21,8}}$ for the transverse lengths, and $z=Z_{19}-Z_{21}$ from the two differences. Then
$$
 z^2+(a-c)^2\le L_{19,21}^2\le z^2+(a+c)^2 .
$$
The bounds are sharp for these two links by varying the angle between their transverse projections at 8. A measured angle fixes the remaining term by the cosine rule.

## Independent frequency or source test

At 19 observe a weak pilot of known phase $\omega_0 u$ using an independent oscillator. A supported observer reads $\omega=\omega_0 F$ since $du/dt=F$. At any timed tail event $t_*$, for example the 193rd issue to 8,
$$
 s_{19}=\frac{\omega(t_*)}{b\omega_0}e^{-bt_*}.
$$
This fixes the outgoing increment through $s_{19}N_{19,8}/M_{19,8}$ with **no comparison of waits between inputs or windows**. A second frequency determines $b$ from the logarithmic frequency ratio per unit proper time. Alternatively, under the [source implication](RADAR.md#the-independent-source-prediction), $q=\log F$ at supported 19 satisfies $q''=G_{19}/2$ and starts flat. For an event after the pulse,
$$
 b=\tfrac12\int G_{19}(t)\,dt,\qquad
 q(t_*)=\tfrac12\int (t_*-t)G_{19}(t)\,dt .
$$
Two moments of the independently calibrated contraction therefore predict the same scale. Replacing $G_{19}$ by $\kappa T(U,U)$ needs the common coupling, stress identification and field implication on this preparation. Carry the sampling and residual bounds through both integrals.

A further check uses only the two late local intervals $h$ at issue and $k$ at registration on any link, with the same late wait. The exponential formula gives
$$
 1+\frac{b\delta_{ij}}{F_i(x_1)}=\frac{e^{bh}-1}{e^{bk}-1}.
$$
Hence under $F\ge1$ each right side minus one, divided by $b$, lower bounds the increment independently of pilot normalization. Sum the four lower bounds along the supported route in both directions to test $2R\le P/3$. This requires the flat early chain and the positive tail on the **same** trial.

### An optical comparison without even a constant late wait

The right side of the interval formula is also the predicted ratio $r$ of the frequency on **first optical arrival** to the emitted frequency of the first late signal. Measure both with independently calibrated local references. In the conformal chart the vector $\partial_{t_{\rm chart}}$ is conformal Killing. Its contraction with the tangent to an affinely parametrized null ray is conserved, since the derivative is proportional to the null norm. A supported unit velocity is $F\partial_{t_{\rm chart}}$. Consequently
$$
 r=F_{\rm arrival}/F_{\rm issue}
  =1+b\delta_{ij}/F_{\rm issue},
 \qquad \delta_{ij}=F_{\rm issue}(r-1)/b.
$$
This uses a direct vacuum ray and the actual spot frequencies, with no intervening conversion. The ratio can be preserved as a local reading and reported later. A frequency measured only after storage need not work. The last equation remains true with arbitrary registration delays. The interval formula can then test whether treating those delays as constant is consistent. In particular a pilot at 19 fixes the outgoing increment to 8 without using **any** registration date if $b$ is obtained independently. For all four directed legs in the supported route, $F\ge1$ and the flat early chain give the necessary condition
$$
 3\sum_{ij}(r_{ij}-1)\le bP.
$$
On the [reversed priority settings](PRIORITY.md) the route bound is $R\le P/3$ under the corresponding flat early hypotheses. Replace the right side by $2bP$. In each case the test compares four late frequency ratios with a source prediction for $b$ and a period measured on 19. It does not require a pilot at any sender. A violation even with lower bounds on each ratio and an upper bound on $bP$ excludes the combined premises. This test requires additional optical measurements. The archive contains none of their frequencies.

## What remains ambiguous

One pilot alone does not generally determine the reverse distance contribution. For $A=19,B=8$, nonnegative late waits imply
$$
 s_A/M_{AB}\le s_B\le s_A M_{BA}.
$$
Take $b=1,s_A=1,E_{AB}=E_{BA}=5$ and $(M,N)=(2,4)$ in both directions. Every $s_B\in[1/2,2]$ works. The increments are $2,2s_B$, the late waits $\log(2s_B),\log(2/s_B)$ and the early waits $3+\log s_B,5-2s_B-\log s_B$. All are nonnegative. They give ranges from $3/2$ to $3$ with the same pilot at A and the same registration laws. The inferred longitudinal offset and transverse distance realize each pair of increments. Use sufficiently early and sufficiently late sends. A pilot at B or a calibrated late wait on one direction resolves this ambiguity.

**Control for the common receiver.** The [exact replay](receiver.py) uses transverse lengths 2, 3 and 5 with changing waits. Adding $1/3$ only to the early wait from 19 to 8 changes the recovered 2 to $4/3$. The independent pilot still gives 2. The late prediction alone would miss the change.

Run `python3 -IBS receiver.py` for the signed contacts and exact examples. Add `--chart` to replay the nominal issue dates. All physical clock and frequency readings in the examples are supplied.
