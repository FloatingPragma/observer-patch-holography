# Three clocks that agree in pairs

**2b · OW-26 and OW-27 calibration · bounded Level 202, opening 1486.** Observer 3 can ask whether its next four receipt intervals will on average be longer than its last three or six. The order of payments alone gives a test. Under the conditions below the answer must be **yes for at least one comparison**, even if 3 is falling freely at an unknown velocity. This tests the use of receipts as physical time.

## What the observers can check

Count positive entries starting at one. An arrow uses the last receipt before dispatch and the corresponding registration by directed occurrence. The one arrow within 8 is between successive receipts on 8’s own clock. Arbitrary causal waits are allowed.

| From | Through 8 | To |
|---|---|---|
| 19[18] | 56 | 3[27] |
| 3[30] | 60 → 61 | 19[20] |
| 19[22] | 66 | 21[34] |
| 19[24] | 72 | 21[37] |
| 21[35] | 68 | 3[34] |
| 19[16] | 50 | 3[24] |
| 19[28] | 84 | 21[43] |
| 21[35] | 68 | 19[23] |

The [replay](joint.py) checks these eight paths on 124 of 992 settings in the [four panels](../../../../openRSI/clock/returns/PACKETS.md). With preparation shift k add $2k$ to indices at 19, $6k$ at 8 and $3k$ at 3 and 21. There are 48, 8, 32 and 36 matches respectively. One example is zero-based row 48 of the first panel, with settings (false, 0, 1, 0, 2, 000).

**Pair controls.** On every match all other receipts can be ordered strictly while each selected pair keeps steady periods. Use date $pn+c$ at receipt n with these integer choices in arbitrary units after subtracting the index shifts above. Each row is a separate reconstruction.

| Pair | First $(p,c)$ | Second $(p,c)$ |
|---|---|---|
| 3, 19 | (166, 0) | (250, −19) |
| 3, 21 | (238, 0) | (236, −169) |
| 19, 21 | (6, 0) | (4, −3) |

Multiply both columns by 10,000 to allow integer dates between them. The replay extends the dates through all eight books. The other six clocks can vary. The pairs need different conversions.

## Why the three together fail

First use any common ordering by dates that lets 19 and 21 count equal intervals on each of their clocks. Write P for 19’s period and h for the positive gap at 8 from 60 to 61 in these dates. The first two paths put 3’s interval 27–30 inside two periods of 19 with at least h to spare. By the next two paths, 21[35] is at least one third of the way from the lower bound 19[22] to 19[24]. Hence the last of the first five paths puts 3[34] at least $8P/3$ after 19[20]. The two means obey
$$
 \frac{t_3(34)-t_3(30)}4-\frac{t_3(30)-t_3(27)}3
 \ \ge\ \frac{7h}{12}>0 .
$$
An affine date for 3 would give zero. The bound still works if P is the mean over 18–20, gaps at 19 are nondecreasing from 18 to 24 and those at 21 nonincreasing from 34 to 37. No observer needs access to an absolute date.

## Could motion account for the discrepancy?

Consider the [plane comparison](VELOCITY.md#eliminate-the-velocity-and-distance) with nondecreasing positive F. Hold 19 and 21 at fixed positions. Let 3 move freely with **any** initial velocity. Allow any timelike motion of 8. Assume only that the proper gaps at 19 are nondecreasing over 16–28 and at 21 nonincreasing over 34–43. Put
$$
 m_i=\frac{\tau_3(30)-\tau_3(i)}{30-i},\qquad
 R=\frac{\tau_3(34)-\tau_3(30)}{4\min(m_{24},m_{27})}.
$$
Then **$R>1$**. This uses all paths except the fourth. It does not identify free motion from a receipt.

**Proof.** In the common phase $\int du/F$ of the two supported observers set 19[20] to zero and use the mean P of 19’s two preceding intervals as unit. Denote this dimensionless phase by t, put $u=U(t)$, $F_0=F(U(0))$ and $f(t)=F(U(t))/F_0$. Thus $f(0)=1$. Use the two monotone comparisons from the [free trajectory](VELOCITY.md), now with 3’s transverse slope,
$$
 w=(W-U(0))/(P F_0),\qquad j=(J(u)-J(U(0))) F_0/P .
$$
Both increase affinely with 3’s proper time. On 19 they equal the integrals from 0 to t of $f$ and $1/f$ respectively. On 21 only w acquires a constant offset. Let $e=w_8(61)-w_8(60)>0$. Both comparisons are at most zero at 3[30], and w there is at most $-e$.

Write s for the phase of 21[35] and Q for its gap from 34. Write T for the phase of 19[28]. The last two paths and the gap trends give
$$
 T\ge8,\qquad T-8Q\le s\le 3T/8,\qquad Q\ge5/8 .
$$
Also $s-Q\ge2$ by 19[22]. Assume $R\le1+e/3$. Extrapolate w along 3 from receipts 24 and 30 using the path from 19[16], whose phase is at least $-4$. Bound the same reading from below through 21[34] and 21[35]. With $I=\int_{-4}^0 f\le4$ this gives
$$
 2+Q\le 2+\int_{s-Q}^{s} f
 \le w_3(34)
 \le -e+\tfrac23(1+e/3)(I-e)
 \le \tfrac23 I-7e/9 .
$$
So $d=2/3-Q$ satisfies $7e/9\le d\le1/24$. Since $I\le2f(-2)+2$, we have $f(-2)\ge1-3d/4$. The mean f over $[0,s]$ is at most its mean on the last Q, at most $2/(3Q)$. The reciprocal mean bound and the path through 21[35] now conflict with extrapolating j from 3[27] and 3[30] using 19[18],
$$
 \frac{8}{3}(1+3d)(1-3d/2)
 \le s\,3Q/2\le \int_0^s 1/f\le j_3(34)
 \le \frac43(1+e/3)\int_{-2}^0 1/f
 \le \frac83\,\frac{1+e/3}{1-3d/4}.
$$
Indeed $(1+3d)(1-3d/2)(1-3d/4)=1+d(3/4-45d/8+27d^2/8)>1+d/2>1+e/3$. This proves the stronger $R>1+e/3$. The projected gap e depends on the reconstruction. The strict ordering survives without a known positive resolution margin.

## One local rule that works on all eight books

There is no contradiction in the records themselves. For 19, 21 and 40 use dates $60n,40n-36,60n-60$ at receipt n respectively. These choices give a witness, with no preferred time origin. At 3, 8, 10, 23 and 38 use the same lookup throughout, indexed by observer, receipt number, [two marks on that payment](../../../../openRSI/clock/returns/PACKETS.md), payer and zero-based position in the signed book. Reconstruct the marks by the registered transfer rule and check the archived endpoint reports. The archive does not separately measure the intermediate marks.

Pool all 992 settings and the [12 grant checks](RECEIPTS.md). The replay constructs 5,952 entries for 836 distinct sets of signed books. Impose a minimum increment of one locally and two across each transfer from the last receipt before issue. Start at −120 and propagate the largest predecessor bound in causal order, checking each prescribed value. All 20,272 distinct inequalities pass. This fits the finite domain. **The earliest dates do not transfer unchanged.** The 12 grant checks add 30 lookup entries and 104 inequalities. Only seven new inequalities use two old entries, and all seven pass the old dates. Yet a chain through new entries forces one revision. From 23[108] at 2128, the steps to 23[109], 10[55], 10[56] and 3[55] cost at least 1, 2, 1 and 2. Thus 3[55] with incoming marks (35,36) from 10 at position 109 needs at least 2134. The earlier table gave 2133. Raising this one old value suffices. These are bounds on a proposed assignment and its transfer to new books.

**Control.** Replace the incoming marks with the running maxima after registration. On rows 512 and 854 of the concatenated panels, 38[61] now has the same key, with marks (39,40), payer 21 and position 120. Row 512 requires 21[61] before it. Row 854 requires the reverse. The incoming marks are (39,39) and (39,38). This rules out the reduced lookup with strict transfer order. Longer local histories could distinguish those cases.

## What the comparison leaves open

Use the **same** assigned readings as proposed proper times in two descriptions. Place the eight at distinct transverse positions spaced 0.01 apart. Support the observers except for 3 and 8, initially at rest and free. Choose either $F=1$ or $F=1+10^{-15}(u+200)^2$. At the chosen origin $t=-200$ set $u=v=-200$. A supported observer has $du/dt=dv/dt=F$ and a free one has $du/dt=F^2$, $dv/dt=1$. Here t denotes each observer’s own proposed reading along that trajectory.

All receipts lie between −120 and 6120. Through the last receipt plus one unit, both coordinates differ from the respective reading by less than 0.001, since $F^2-1<10^{-7}$ up to $u=6200$. Issue each burst in order within the next quarter unit after its preceding receipt, and initial issues near −150. Every matched transfer has time to cross at most 0.07 with room to wait. This realizes both accounts for the tested receipt orders with arbitrary registration delays.

**One distinguishing comparison.** Let 19 send two light signals to supported 21 and time the returns. Keep the proper turnaround at 21 the same, with prompt detection at 19. Each transverse leg of coordinate length L maps its send reading to a receive reading with derivative $F(u)/F(u+L)$. The ratio of return spacing to send spacing equals one in the flat example and is strictly smaller in the other. A constant unknown turnaround preserves the distinction. The paid paths do not certify those delay conditions. This separates two examples in principle, without claiming the small difference is resolved.

A [separate test with prompt registration](NORMAL.md) keeps the entire planar survey identical while changing the prediction for a normal release.

Run **python3 -IBS joint.py**. The signed orders are evidence for the inequalities. Proper clock trends, support, freely moving matter and the relation of source strength to geometry need independent evidence. Neither gravitational attraction with an unfitted strength nor a light deflection follows from these orders.
