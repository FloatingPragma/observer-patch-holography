# Which directional payments can four price observers recover?

**The paid stock and next-door prices at T = 32676884 and its three neighbours identify every directed payout between two cuts, once the inputs to those four sites are known.** On the original optical experiment they also identify *which neighbour admitted a single unit*, given only its total. This works on the 1940 flight and on its substitute at the last payer; their four-site mechanical panels agree. Earlier delivered receipts distinguish the source histories. [Original nine-channel experiment](../README.md) · [Plan](PLAN.md)

### Recover the paid traffic (2a, 2b)

At each cut the observer pays tasks on a copy up to refusal, then makes a witnessed payment with one new grant. This establishes its holding and ready door on these occupied preparations. For each site $u$, the start and final doors give the number $r_u$ of payouts modulo three, in $\{0,1,2\}$. Starting from the measured door, those $r_u$ payments fix an initial directed count on every edge. Each additional complete turn sends one more unit down every door.

Write $z_u$ for the number of extra complete turns, $G_u$ for local grants **plus external arrivals**, and $A_{uv}$ for the number of working doors from $u$ to $v$ within the region. Stock conservation gives

$$
(3I-A^\mathsf T)z=G+\mathrm{incoming}_{r}-r-(s_{\rm end}-s_{\rm start}).
$$

The solution is unique if each site has a path to an exterior door. A homogeneous solution of $(3I-A)q=0$ attains its largest absolute value somewhere. Propagation of that value along each outgoing door reaches a grounded exterior value of zero. Thus the matrix and its transpose are invertible. For a closed component with all doors internal, the transpose has a kernel and the uniqueness argument fails. For the optical four-site star, if the right side is $b$, $z_T=(3b_T+b_A+b_B+b_C)/6$ and $z_j=(b_j+z_T)/3$ at each leaf. Fractional or negative complete turns exclude the proposed input.

There are no unmetered interior arrivals in the registered protocols. With a known total of at most two units distributed among A, B, C, any alternative distribution changes each leaf's solution by the change in its admissions divided by three. Since the center correction is zero and a nonzero difference of size one or two is not divisible by three, exact prices identify the distribution. In the original archive, **288 endpoint comparisons** match the withheld directed payments through incidence, payout and the first reply, or through the closed and blank controls. Omitting the incoming unit fails the integrality test on all 72 active preparations. [Reader](read.py) · [Original receipts](../books.json.gz)

### A full turn, a hidden inlet and a visible order

Start 22 independent continuations at T's first receipt from A on the original 1940 flight. Add two units at T. Its next three payments reach A, B and C; all four ready doors finish where they started. The prices recover the complete turn. On separate forks fund only the three neighbours and let each admitted unit buy one outgoing payment. For totals zero, one, two and three the closings give respectively **1, 3, 6 and 8 distinct responses** across the **1, 3, 6 and 10** possible distributions. Three grants all at A, all at B and all at C produce the same holdings and doors at all four observers. Each active neighbour pays T and its two distinct exterior recipients. Those six exterior recipients distinguish the three preparations. Under identical further inputs and service, with outside arrivals controlled, the four local mechanical responses continue to agree.

With one grant at B and one at C, reverse just their order of service. T reads incoming slots **4 then 3**, or **3 then 4**. The same starting and closing prices and known admissions recover the same edge multiplicities. T's own words retain the order. [New bilateral receipts and price panels](books.json.gz) · [Acquisition](acquire.py)

### What this establishes for recoil

Any independently calibrated additive vector per directed payment can now be summed from the two panels. A choice of impulse weights still needs a physical measurement. On an exact return the antisymmetric *path current* of the bond vanishes; momentum flux into a target instead subtracts the outgoing momentum vector from the incoming one. [Same-contact backscatter budget](../../backward_energy/README.md)

The archive gives a further control. Fix output $j$. At T itself every incident arm produces the same mechanical change through its first payout: one holding and the door to $j$ beforehand, then one holding and its next door afterwards. Suppose the target recoil vector $R_j$ depends only on these two local prices. In a common inertial frame let the incident momentum be $-p_i u_i$, the outgoing momentum be $p'_{ij}u_j$, and let $J_{ij}$ be all other net momentum delivered to this system, with any unobserved outgoing impulse subtracted. Momentum conservation then requires

$$
\big\|J_{ij}-J_{jj}\big\|\;\ge\;p_i |\sin\angle(u_i,u_j)|.
$$

Subtract the two runs and project perpendicular to $u_j$; the common target recoil and both outgoing terms drop out. A calibrated nonparallel incident momentum and an independently smaller bound on that differential guide impulse would exclude the local-price recoil assignment without measuring the outgoing energies. The present records identify the contact and its cost. They supply neither a calibrated incident momentum nor this guide bound.

Run `python3 -IBS read.py` for both archives. In the simulator environment run `python -IB acquire.py` to reproduce the new books on physical Level 202 collars three and four.
