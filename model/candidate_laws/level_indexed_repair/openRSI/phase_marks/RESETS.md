# What gravity could 40 predict if every receipt resets the source?

**2a and 2b · OW-26/27 calibration · the same 1486 books as [seven crossings](FALL.md).** Only ask at 10 whether the balance is odd, and only after complete payments of three jobs. Permit a new preparation after **every receipt**. In eight intervals the answer must change with no receipt between the two readings. In each, 10 makes three payments, to 3, 23 and 42 in order. The third row allows a separate generator for each payment. Under the optical, energy and detector tests below, a clock interval T at 40 predicts a minimum inward acceleration g on release at 19.

In units with light speed one set $\ell^2=G\hbar$. The entries are strict lower bounds, rounded down. The prediction is for the whole source. The two columns on the right use a different source and a shorter interval.

| Permitted control within each flip | 10 funded, $T/\ell$ | 10 funded, $gT^3/\ell^2$ | 3 funded, $T/\ell$ | 3 funded, $gT^3/\ell^2$ |
|---|---:|---:|---:|---:|
| One fixed generator, certain answers | 42.8 | 11,083 | 34.3 | 3,308 |
| One change of generator, certain answers | 31.1 | 5,874 | 25.0 | 1,753 |
| Up to three generators in succession, certain answers | 25.6 | 3,964 | 20.5 | 1,183 |
| One change, error at most 0.0001 per endpoint and near-tangent pilot | 28.9 | 5,728 | 23.2 | 1,709 |

The books establish the flips. No optical or acceleration measurement, physical time conversion, passive sampler or coverage of its energy is inferred from those books. Arbitrarily fast external switching can eliminate the energy bound even for a perfect bit.

## From signed records to the one-bit test

Use bounded Level 202, the 104 contrast after first clearance. The prepared site receives 103 further units once and starts at 104. The [original acquisition](../../experiments/tidal_shape/registration/sky/drives.py) and [enclosure rule](ENCLOSED.md) fix the segment and the matching directed ordinals. Between two numbered receipts at 40, use the earliest path through 23 to 10 and the latest return on that route. With 3 funded, extend the path through 10 to 3. A local entry number counts both issues and receipts starting at one in the segment.

In an uninterrupted run starting just after a receipt, the first six issues require two complete payments of three. The sender retains one unit. If a visit paid fewer than three, more issues would require a new receipt or grant by [the service rule](../../SPEC.md#opening-and-service). The same reasoning applies to the next triple in a run of nine. After the first and second triples, the balances differ by three. The parity bit flips. Its value is available from the signed prefix and the opening balance.

For 10, each row lists the **later** service completion k. The first reading is at k−3. Both completions precede the returning dispatch. A final incomplete group of issues contributes nothing.

| Receipts at 40 | k at 10 | Balances at k−3 and k |
|---|---|---|
| 1–4 | 21 | 92 → 89 |
| 4–7 | 48 | 77 → 74 |
| 7–10 | 75 | 62 → 59 |
| 10–13 | 98 | 49 → 46 |
| 13–16 | 117, 125 | 38 → 35, 34 → 31 |
| 16–19 | 148 | 21 → 18 |
| 19–22 | 175 | 6 → 3 |

Thus T from receipt 1 to 22 covers seven round trips and eight flips. Using **one** interval 1–10 in place of the first three adds k = 29, 32, 56, 59 inside it. For instance the first return under the old cut dispatched at 28, too early for 29. The new partition gives five trips and twelve flips. Intervals ending at 29 and 32 touch at a common reading. They have disjoint interiors.

With 3 funded, use receipts 1–4, 4–7 and 7–10. The respective k at 3 are (25, 44, 52, 63), (90, 102, 113, 121) and (140, 148, 156, 167, 179). This gives three trips and thirteen flips. [Replay](resets.py) checks all 288 preparations, including both intake orders.

## The physical comparison

* For each flip require a single fixed two-outcome readout on independently stopped copies of the same evolution between the two completed postings. No date, index or answer enters the readout. The two samples resolve the posted bit inside the causal brackets. Different intervals may have unrelated preparations. Shared endpoints use consistent readings.
* Within a flip the whole apparatus used for the response evolves unitarily in at most r constant-Hamiltonian pieces. At a switch the Hamiltonian may jump. The state must remain continuous. Charge the mean excitation above the ground on **each** piece in the stationary units of 40. Include all active memory, timing, feedback and power. A free pulse changing the state, a changing readout or an omitted controller can invalidate this test.
* Keep [the source, crossing and pilot premises](FALL.md#the-physical-premises). In particular use one static spherical geometry, the same independently calibrated G and the interior mass inequality $G E_i\le Z$ for each piece. The outward pilot has spacing ratio $n\ge1$ and arrival to launch sine ratio at most $1/2$. Launch tangentially for the first two rows, or with sine at least 0.9999 for the third. Use the same near-tangent crossing bound as [the optical calculation](FALL.md#finite-resolution-and-controls). Test g by short radar ranging to a probe released from rest at 19.

These conditions admit outside input at all the receipts. An empty intake book alone cannot enforce isolation even for a single flip.

## Sharp action for a bounded number of switches

For one constant generator write $y=(E-E_{\min})t/\hbar$ in its spectral distribution on the entering preparation, and use the angle $\theta=\arccos|\langle e^{iy}\rangle|$. A mixed preparation can be purified with an idle reference. We use the [arbitrary-fidelity Margolus–Levitin bound](https://arxiv.org/abs/2301.10063). Here is a derivation giving the convexity needed to price switches.

Let $x_*$ solve $x\cot(x/2)=1$ in $(0,\pi)$. For $x_*\le x\le\pi$ put
$$
 a=\frac{\sin x-x\cos x}{1-\cos x},\qquad
 d=x\cot(x/2)-1,\qquad p=\frac{-d}{1-d}.
$$
Then $y\ge a(1-\cos y)+d\sin y$ for $y\ge0$. The difference vanishes at 0 and x. Its derivative starts positive and has two roots per turn, with a minimum of the difference at x since the second derivative there is $(x-\sin x)/(1-\cos x)>0$. Each further turn adds $2\pi$. Averaging yields
$$
 \langle y\rangle\ \ge\
 f(\theta)=\max_x\{a-\sqrt{a^2+d^2}\cos\theta\}.
$$
The maximum is convex and nondecreasing in $\theta\in[0,\pi/2]$. Place mass p at x and the rest at zero. Its complex mean points along $(a,-d)$ when nonzero, since $a\sin x-d(1-\cos x)=1-d$. Both inequalities are equalities. As d decreases from 0 to −1, $4p(1-p)\sin^2(x/2)=\sin^2\theta$ covers the full range. Thus $f(\theta)=px$ at the corresponding x.

Endpoint error at most $\epsilon<1/2$ on opposite bits bounds the absolute overlap by $2\sqrt{\epsilon(1-\epsilon)}$ by Cauchy–Schwarz on the two outcomes. The projective angles of the pieces sum to at least the angle between the endpoints. Indeed decomposing two rays along an intermediate ray and its orthogonal complement bounds the endpoint overlap below by the cosine of the sum whenever that sum is acute. Insert zero-length pieces if needed. Convexity gives the sharp single-flip price
$$
 \sum_{i=1}^r E_i t_i/\hbar\ \ge\
 L_r(\epsilon)=r f\!\left(\frac{\arccos(2\sqrt{\epsilon(1-\epsilon)})}{r}\right).
$$
To attain it take two real unit vectors with components $(\sqrt{1-\epsilon},\sqrt\epsilon)$ and the reverse in the measurement basis. Divide the shorter arc into r equal angles. For each piece use the two-level construction above, rotated to send the entering ray to the next one. Two ordered ray pairs with the same overlap magnitude are related by a unitary. This proves sharpness for the isolated bit task. Simultaneous saturation of the geometry and apparatus bounds is unnecessary.

$L_1(0)=\pi/2$. At $x=2.526$, the supporting inequality gives $L_2(0)>0.8325$ and $L_2(10^{-4})>0.8118$. For three pieces and exact endpoints take $x=2.4171$ and $\cos^2(\pi/6)=3/4$. The same rational bounds give $L_3(0)>0.5618$. Conversely with r arbitrary use phase $\pi$ and excited weight $\sin^2(\pi/(4r))$ in each rotation. Total action is at most $\pi^3/(16r)$ for an exact flip. This explicit control illustrates [the obstruction for time-dependent generators](https://arxiv.org/abs/2303.09423). A controller outside the accounting can make a mean-energy inference fail.

## From one bit to the release

Use the [crossing and acceleration inequalities](FALL.md#predict-the-release-without-using-it-in-the-fit). D is one radial light crossing in 40's units, $Z=M/F_B$ is the exterior mass length divided by 40's lapse, $D/Z>C$ with C = 2.411 or 2.13 for the near-tangent test, and $gD^2/Z\ge2/3$. For j trips and N flips of price L, summing **disjoint** times gives
$$
 T\ge2jD+NL\ell^2/Z,\qquad
 T^2>8jNCL\ell^2,\qquad gT^3\ge18j^2NL\ell^2 .
$$
For 10 use $(j,N)=(7,8)$ for g. For T take one quarter of that time inequality plus three quarters of the one for $(5,12)$. This gives $T\ge11D+11L\ell^2/Z$, hence $T^2>484CL\ell^2$. This is a convex combination of bounds on one duration. No flip is charged twice. For 3 use $(3,13)$ throughout. If only $\eta G E_i\le Z$ is established, multiply L by the coverage fraction $\eta$.

Run **python3 -IBS resets.py** here. It checks the endpoints, stock differences and rounded bounds using rational enclosures. The external-control and optical hypotheses still require independent evidence.
