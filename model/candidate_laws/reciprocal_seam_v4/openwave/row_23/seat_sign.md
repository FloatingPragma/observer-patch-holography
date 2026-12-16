# Reading a charged exchange with seat questions

**2a · Six controlled continuations replace the ideal odd-sign detector**
on the two [crossings](third_crossing.md). They use two further release
writes apiece. One extra booked swap on an outer link distinguishes a
price reversal invisible to all four centre-only booking choices in
this two-write analyser. Once calibrated, the instrument also gives
the exchange mean for arbitrary inputs in that same pair of placements.

[Replay](seat_sign.py) · [Raw rates and error intervals](seat_sign.json) ·
[Independent checks](test_seat_sign.py) · [Registered operations](../../SPEC.md)

## The appointments

Use Level 202 r13952, release `20261203-electric-seams-v1`, seed 2026120202,
shot 0, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
Keep the two [paths and preparations](third_crossing.md). Seat 2 is
1370751981 or 1370965884. The same four holders keep two lowers, two
vacancies, fields $(0,f,0)$ at launch and their balanced exterior.
Write $ij$ for the two occupied seats. C acts on 12 and O acts on
01 and 23 in parallel. From release count each local write including waits.

| Target stop | Check only seats 0 and 3 | Left and right placements | Free sequence with analysis |
|---|---|---|---|
| 1 | occupied, empty | 01 and 02 | C O C |
| 3 | empty, occupied | 13 and 23 | C O C O C |

At the target stop record the outer check with probability $F$. A
separate copy gives the joint right probability $Fp$. The input to C on
this flag was left only, since before write three at most one lower
has crossed the central cut. The two outer seat questions preserve the
coherence within this pair. Do not resolve either central seat here in
the continuation trials.

Let S be the **booked whole exchange** on 12, including its electric
write. Use either no outer booking ($j=0$) or a booked whole exchange
on 01 ($j=1$), denoted $W^j$. From the check, do in chronological order

$$
 S^i,\quad O,\quad W^j,\quad S^k,\quad C.
$$

Use $(i,k)=(0,0),(1,1),(0,1)$ at both $j$. Ask sharply for the
final placement. A miss at either end of the analysis scores zero.
All probabilities below are joint over all launches, with fresh copies
per setting. For each $j$ take the following four scores divided by $F$.

* $Y_j,Y'_j$ are the right rates at 00 and 11.
* $H_j$ is the **sum** of the two surviving rates (either placement)
  at 00 and 11. It can exceed one.
* $L_j$ is the left rate at 01.

These are simulated follow-ups. As in the [neutral program](../consensus/turn_phase.md),
the appointments, sharp detectors and preservation of phase are supplied.
Bookings take separate records outside the release count, with no free
interval or extra relative phase inserted. Using two charged turns in
place of S would generally be wrong. No controlled neutral-to-charged
gate or comparison of different net inventories is needed.

## Inversion

Write the central block as the same symmetric unitary
$U=\left(\begin{smallmatrix}\alpha&\beta\\ \beta&\gamma\end{smallmatrix}\right)$
on both visits. Set $p=|\beta|^2$, $c=\bar\alpha\beta=J+iK$ and
$t=p(1-p)=J^2+K^2$. The normalized flagged input to the analysis is
$(\alpha,\beta)$ up to a common phase. Its odd probability is $1/2-J$.

Inside the selected pair, O followed by $W^j$ has diagonal return
amplitudes $a_j,b_j$. It preserves the number on each side of the
middle. No other output can re-enter the pair through the final S or C.
One placement has both outer contacts equal and thus unit survival.
The other has two unlike contacts. Write $z_j=\bar a_j b_j=Z_j+iI_j$.
Multiplying the two paths and using $\bar\beta\gamma=-c$ gives

$$
 H_j=|a_j|^2+|b_j|^2,\quad |z_j|^2=H_j-1,\quad
 L_j=t(H_j+2Z_j),
$$
$$
 Y_j=tH_j-2\Re(c^2 z_j),\qquad Y'_j=tH_j-2\Re(c^2\bar z_j).
$$

Thus $Z_j=(L_j/t-H_j)/2$, $I_0^2=H_0-1-Z_0^2$ and

$$
 K^2=\frac12\left[t-\frac{2tH_1-Y_1-Y'_1}{4Z_1}\right],\qquad
 Y_0-Y'_0=8JK I_0 .
$$

**Orient the gain.** On the unlike 01 contact $W$ replaces a stay by
a hop. Its transfer probability is $(H_1-1)/(H_0+H_1-2)$. This and
$p$ both exceed .49 on the checked intervals. Assume the centre and
outer hopping coefficients have a common sign and magnitudes at most
one in radians per active write. On either block, with right minus left
price $d$ and hopping entry $-g$, the transfer is
$(g\sin u/u)^2$ for $u^2=g^2+d^2/4$. The rates imply
$u\le |g|/\sqrt{.49}<\pi/2$. Hence the imaginary part of conjugate
stay times hop has the same sign on both blocks, even for unequal
prices and arbitrary common block phases.

The active placement is right at stop 1 and left at stop 3. It follows
that $K\Im(\bar z_0 z_1)$ is positive at 1 and negative at 3, since
the latter uses the conjugate outer product. The measured margin
$Z_1^2(H_0-1)-Z_0^2(H_1-1)>.054$ makes $-I_0 Z_1$ dominate $Z_0 I_1$
in that imaginary part. Thus $G=4KI_0$ has sign $-\operatorname{sgn}Z_1$
at 1 and $+\operatorname{sgn}Z_1$ at 3. This yields

$$
 J=(Y_0-Y'_0)/(2G),\qquad O_{\rm joint}=F(1/2-J),\qquad r=J/p=d/(2g).
$$

With this calibration a different input in the same block need not
have come from a left launch. Let $R_{ik}$ be its joint right rates
for the four central bookings at $j=0$. Put $B-A=|b_0|^2-|a_0|^2$,
equal to $H_0-2$ at 1 and $2-H_0$ at 3. Summing over the pre-swap
averages out the population difference and imaginary coherence. For
the unnormalized exchange mean $X$,

$$
 GX=R_{00}+R_{10}-R_{01}-R_{11}-(1-2p)(B-A)F .
$$

The joint odd rate is $(F-X)/2$. The tests include four linearly
independent density matrices. Resolving the central seats at the
target stop erases the off-diagonal signal. This reads a mean from
fresh trials. It does not implement a repeatable sharp sign projection.

## Tests and limits

Give each individual probability absolute uncertainty $10^{-7}$,
including numerical and preparation error. This is a resolution
requirement on calculated rates. Allow twice that for the sum in
`kept` before division. Interval arithmetic gives $|G|>.962$ and
$\chi/g\in[.01178916,.01178935]$ under the
[first-price model](third_crossing.md). The reconstructed first odd
frequencies agree with the [separate sign counts](../rest_reference/electric_inputs.json)
within their .000007664 allowance. On both paths the price comparison

$$
 Q(f)=\frac{r_2(f)-r_1(f)}{r_1(0)-r_1(-3)}
$$

is within .000064 of 1 at every native field. The earlier outer-fee
control also gives 1. With $-f/18$ added to 23 alone the four answers
are within .00008 of $2,5/3,4/3,1$ respectively. No price or ideal sign
reading goes into the decoder. The previous receipt supplies the
deliberately matched outer fees for the control alone.

**Why include W?** Reverse each electric price and add $-2g$ per
active unlike pair. The altered generator is $-DHD$, where $D$ gives
each placement the parity sign of its seat sum. The new evolution is
$D\bar U D$. From a sharp launch every free seat rate survives conjugation.
On the checked blocks each S anticommutes with D, adding only an
overall sign. At $j=0$ all four booking choices therefore miss the
reversal even though the true odd rate becomes $F-O_{\rm joint}$.
W acts alike on one placement and exchanges unlike seats on the other,
breaking the equivalence. The raw mixed left rate changes by more
than .059 on every native setting in this control.

**One more free write breaks the ambiguity even without W.** After
C and the stop-1 outer check, run O, booked S, C, O. Omit the intermediate
read after the second C. Ask only whether seat 2 holds a lower at
write four. On both paths the native minus reversed probability is
−.51555894 at $f=-3$ and −.56135459 at $f=0$. At S the central seats
can be alike or unlike on different paths. S commutes with D on the
former and anticommutes on the latter. The last O lets both types of
path contribute to the same final placement. Resolving 0 and 3 after the second C and pooling all outcomes
again gives identical seat-2 rates. This longer test distinguishes
the two specified generators. It does not by itself invert the odd rate.

The result concerns one active exchange scale and a discrete second
crossing. Absolute rest energy, a conversion to voltage and a charged
threshold for running with physical momentum remain open.

Replay with
`.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.openwave.row_23.seat_sign`.
