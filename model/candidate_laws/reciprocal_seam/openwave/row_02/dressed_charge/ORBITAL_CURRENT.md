# Can the receiver read the turns from charge motion?

**Thirty local comparisons separate both angular signs.** A push on the negative lower gives opposite initial responses on the two [stationary lines](ORBITAL_BALANCE.md). At the chosen push ¾ of the signal stays in the two lines. This retained part is unchanged. All the mean work comes from the remaining quarter. The initial slope therefore cannot serve as a free recoil measurement of the selected excitation.

[Charge counts and work](orbital_current.py) · [Independent propagation and integer identities](test_orbital_current.py) · [Work versus motion on a different aperture](../../row_14/invariant_recoil/README.md)

## Local readings of two angular signs

Use the booking 79044661257994 on `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. At A 1553752664 the upper flag of H 1553752688 selects L. B 1553752667 prepares one U on the four-dimensional empty-axis reference at port 10. Use the uniform mixture, signed delivery, separate line flags, clock and charge controls of the [two-stock experiment](ORBITAL_BALANCE.md). These are simulated measurements on fresh copies. The bridge and faces stay parked during the tests. Internal exchanges have unit gain.

Write $s=-1,+1$ for the lower and higher lines respectively and $P_s$ for their projectors. For each of B's 30 internal contacts $i<j$, take separate copies and apply $(I\pm iS_{ij})/\sqrt2$. Record whether the negative reading is at $i$. Use **half the difference** of the two rates. This is the current into $i$ per neutral exposure,

$$
 J_{ij}=\tfrac i2[n_i,S_{ij}]
$$

with $n_i$ the negative flag. Indeed the pulse difference cancels both diagonal terms. The other end gives the opposite current. The pulse uses the whole exchange including the upper. It is not a measurement on the lower alone.

For either normalized frame $v$, let $r=1$ for the slow bearings and $r=-1$ for the fast ones. Weight each current by the oriented volume $w_{ij}=v_x\cdot(v_i\times v_j)$, taking $x$ to be the gateway. Let $O_x$ be the corresponding [five-bin sign](ORBITAL_BALANCE.md#which-observer-keeps-the-orientation). On every state of the selected line, including mixtures with a retained reference,

$$
 P_s\left(\sum_{i<j\ {\rm adjacent}} w_{ij}J_{ij}\right)P_s
 =\frac{O_xP_s}{4-s(3\sqrt2+r\sqrt{10})}.
$$

Here is a finite proof. Use the 132 placements of the two distinct stocks and $D=2K-10I$ from the chamber. Assemble $B=240P_s=(2I+s\sqrt2 D)(60P)$ from the integer projector. Set $a=\sin(2\pi/5)$, $J=10\sum w_{ij}J_{ij}/(ia)$ and $F=5O_x/(ia)$ on the nonzero Fourier bins, assigning zero to bin zero. The [exact check](test_orbital_current.py) multiplies the matrices in the basis $1,\sqrt2,\sqrt5,\sqrt{10}$ and verifies
$$
 (4-s(3\sqrt2+r\sqrt{10})) B J B=480 F B .
$$
It uses the registered coordinates and the five powers of the positive vertex turn. The sixty proper turns preserve both oriented frames and act transitively on the axes. Thus the check at one port proves the formula at all twelve. The weights are fixed by the two frames, with no fit to the measured currents.

For a positive sign at 10, the other frame gives an interval containing zero with absolute endpoints below 0.000063. The measured intervals in the selected frame are

| Line | Slow | Fast |
|---|---:|---:|
| Lower | 0.08762 to 0.08775 | 0.19677 to 0.19690 |
| Higher | −0.29376 to −0.29363 | 0.34244 to 0.34257 |

These signs are read statistically on repeated copies. The areas refer to the port chart. Assigning a magnetic moment would require a calibrated physical field on that same chart.

## Which stock takes the work?

On a new copy take the uniform mixture $P_s/4$. Apply separate position phases to L and U. Let $\alpha,\beta$ be their differences across a selected edge. Summing over the other stock's locations, let $a$ be the real coherence for exchanging L with a vacancy, and $b$ the coherence for exchanging L and U. Exchanging U with a vacancy gives the same $a$ by symmetry. A phase step changes the mean odd probability on that edge by

$$
 a(2-\cos\alpha-\cos\beta)+b(1-\cos(\alpha-\beta)).
$$

All edges are equivalent. Summing the diagonal entries of $P_s/4$ on adjacent placements gives probability $p=(1-s/\sqrt2)/2$. The two orders have equal amplitude by symmetry, so $b=p/60$. Each word has ten incident contacts counting the shared edge twice. Its mean diagonal contribution to $K$ is $5-p/2$. Subtracting $30(2a+b)$ gives $5+s/\sqrt2$, hence $a=-(1+s/\sqrt2)/120$.

The plate advances port 10 and its five neighbours by $\theta=\pm\pi/3$. Ten edges cross the boundary. On matched copies measure every odd probability before and after each push and average the two signed work increments. Repeat on the same initial U reference without L. With a joint push, each crossing on the reference contributes $-(1-\cos\theta)/40$ from the even, zero-sum upper mixture. The L-only plate does nothing on that reference.

| Line | Push | Work | Reference | Difference |
|---|---|---:|---:|---:|
| Lower | L only | 0.05893 | −0.00001 | 0.05894 |
| Higher | L only | −0.05893 | −0.00001 | −0.05892 |
| Lower | Both | −0.02441 | −0.12500 | 0.10060 |
| Higher | Both | −0.14226 | −0.12500 | −0.01726 |

These are neutral exchange units with error below 0.00061 in each difference. The bridge flux does not change.

## Where the kick goes

Let $X$ indicate L on the advanced hemisphere. Sum the signed local currents into that hemisphere. The instantaneous rate equals the derivative of the kick work because differentiating $e^{-i\theta X} K e^{i\theta X}$ inserts $i[K,X]$. For L alone the work is $10(a+b)(1-\cos\theta)$. Taking the difference of the two currents divided by $2\sin\theta$ therefore measures the small-angle slope. Its inverse is **8.4810 to 8.4894** on the lower line and **−8.4895 to −8.4811** on the higher line, in action times neutral exposure per squared hemisphere step. A negative slope means a reversed response on this preparation.

Inversion takes $X$ to $I-X$ and both lines are even. Thus $PXP=P/2$ and
$$
 Pe^{i\theta X}P=e^{i\theta/2}\cos(\theta/2)P .
$$
At the tested angle the survival probability is exactly ¾. For either starting line the retained part has its original energy and state, and $K$ has no cross term with the discarded part. The work comes entirely from departures. In particular no motion of this retained signal can be inferred from that nonzero work. This exclusion concerns the stated phase plate and line selection.

## Can another pattern keep the same signal?

For **every single-stock position phase**, the retained result is a scalar. In fact for the position flag $n_i$ of either stock,

$$
 P n_i P=P/12,\qquad P \sum_i e^{i\theta_i}n_i P
 =\left(\tfrac1{12}\sum_i e^{i\theta_i}\right)P .
$$

The [integer check](test_orbital_current.py) multiplies the columns at each of the twelve positions by their transposes. No choice of the phase pattern moves the retained orientation or changes the mixture of the lines.

As a control, allow an arbitrary joint phase on each ordered placement. Preservation of the entire selected space is equivalent to commuting with $P$ because the gate is unitary in finite dimension. Two words linked by a nonzero projector entry must have the same phase. The twelve antipodal words have zero weight. The other 120 form two connected components by this test, adjacent and nonadjacent pairs. All entries across the parts vanish and within either part every pair is linked in at most two steps. Thus the only nontrivial preserving phase, up to a common phase on the support, turns the adjacent words. Write $A$ for their flag. The integer check also gives

$$
 P_s A P_s=\tfrac12(1-s/\sqrt2)P_s .
$$

Consequently $e^{i\theta A}$ transfers $\sin^2(\theta/2)/2$ to the opposite line with no loss from the two-line space. This supplies a positive detector control for internal energy transfer. Changing a relative separation phase this way is a joint intervention.

## What survives replacing the lower?

The same compression has a second consequence. Measuring **only** the position $i$ of L gives probability $1/12$ for every input in the selected space, even with an untouched reference. Conditioned on $i$ the map $\sqrt{12}\,n_i P$ preserves inner products. L is now fixed and all the remaining position amplitudes are on U.

In a separate control A supplies an unsplit double at port 8 after the original delivery. B brings the known lower to port 10 by a transposition, exchanges it with that double and undoes the transposition. The upper returns to its former port in each term. Since L and D have the same charge, the bridge retains the reading 3. This control uses an extra store and parks further repair. The original L stays at A.

B can restore the full incoming word of amplitudes on **D and U** without knowing its energy or sign. Supply a blank control at 0. Reflect about the observed negative position with control 0 and use the selector $P$ with control in $c=(a,\sqrt{1-a^2})$, $a=\sqrt{12}\sin(\pi/14)$. More explicitly, set $B_0=n_i\otimes|0\rangle\langle0|$ and $G=P\otimes|c\rangle\langle c|$. Starting at the measured column with control 0, apply $(I-2B_0)(2G-I)$ three times.

For each normalized input $u$, the starting column and $u\otimes c$ have overlap $a/\sqrt{12}=\sin(\pi/14)$. Projecting one onto the other's space gives this coefficient times the other by the compression above. In their plane the two reflections increase the angle toward the target from $\pi/14$ by $2\pi/14$ each time. After three repetitions it is $\pi/2$. The [replay](orbital_current.py) checks the entire projector for every $i$. There is no final selection. The result requires the supplied coherent reflections. Recording **both** positions instead destroys the angular signs. This explains why even perfect recovery of these two signs cannot identify the original negative stock.

Seed 79044661258008. Use $2^{38}$ simulated trials per retained setting and a simultaneous 99% binary radius $d=\sqrt{\log(8192/0.01)/(2\cdot2^{38})}+10^{-9}$ for up to 4,096 means. A current costs $d$, the weighted reading costs $d\sum|w_{ij}|$, the slope $10d/|\sin\theta|$, and a work difference at most $120d$. Invert the two endpoints only when the slope interval omits zero. These limits assume the stated calibration and ideal prepared lines.

~~~sh
python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.orbital_current
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_orbital_current.py
~~~
