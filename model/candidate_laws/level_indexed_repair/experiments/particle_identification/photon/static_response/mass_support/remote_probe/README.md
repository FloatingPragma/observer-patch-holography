# A distant receiver measures a change in screening

Observer **32670721** read the same 240 outward payments on four source profiles. Holding each exterior neighbour on its first hop changed the four readings to **160, 157, 158 and 157**. The two independent contrasts recover the boundary shift of **1/3** without using the absolute gain of the receiver. Two additional freely routed grants reached separately priced catchers and changed the receiver's clock. They left every contrast fixed. These results repeat on complete Level 1 and on two Level 202 collars. [Native tickets and paid bids](books.json.gz) · [Independent reader](read.py)

### What the observers measure (2a, 2b)

The six ring workers each start with one resident. The calibrated boundary permits each of their exterior neighbours to forward, retaining two units for every one returned over full door cycles. The comparison holds those neighbours as collectors. Mobile grants may move throughout the permitted aperture until clearance. The intact outer boundary, chosen service permissions, grant profiles and inactive ballast are laboratory controls. [Original boundary calibration](../../README.md) · [Registered profiles](PLAN.md)

Write $A=L+(2/3)I$ for the original work operator, where $L$ is the six-cycle Laplacian. Let $B=3A$; its diagonal is 8 and the two adjacent entries are −3. The baseline admits 160 grants at every ring worker and parks 80 outside. For a perturbed exposure give the ring the baseline plus $40B e_j$ and leave the ballast empty. These are nonnegative, equal-total funding programmes. Move $j$ to stations 2, 3 and 4 in ring order. Site 3 is opposite the receiver, which counts just its own issues to 32670726. That payee confirms every one. On the near-boundary baseline the receiver also gets 320 receipts. Its count rises to 322 with the two mobile grants at ring sites 3 and 4. Run alone on that mounting, they deliver one unit each to 33360903 and 32674310. Each receiver can then buy a task for one grant instead of two. Reversing the service scan preserves the measured contrasts.

| Boundary | Baseline | Change for 2 | Change for 3 | Change for 4 |
| --- | ---: | ---: | ---: | ---: |
| Exterior forwards | 240 | 0 | 0 | 0 |
| Exterior holds | 160 | −3 | −2 | −3 |

Let $c_2,c_3,c_4$ denote the three changes. For a common linear response $G$ on these source variations, $-c_3/120$ measures $H_1=[G(-A)]_{03}$ and $(8c_3-3c_2-3c_4)/360$ measures $H_2=[GA^2]_{03}$. On the held boundary these are $1/60$ and $1/180$. Their ratio is **1/3**. Independently the retained fraction of exterior payments went from 2/3 to 1, the same shift. The original boundary has $H_1=H_2=0$.

For each probe alone, every active worker recovers its original stock and ready door after an integer number of complete turns. Therefore admitting *any* common finite set of extra grants at active workers after either profile adds the same directed counts to both histories. Stabilizing them together has the same directed counts by the abelian property of the fixed working aperture with held collectors. The independent reader checks this on every directed contact for the two mobile grants. Payment order, clocks and other instruments can distinguish the exposures. [Native acquisitions](acquire.py) · [Stabilization comparison](../../target_work/paired_releases/README.md)

### Which physical masses would affect these readings?

Suppose the same physical current has response $G=C+ZA^{-1}+\int_{t>0}(A+tI)^{-1}\rho(dt)$, with nonnegative common spectral weight, a massless pole of unknown strength $Z$ and an arbitrary site-local prompt response $C$. Require finite readings (or a common subtraction with the finite residuals below). Put $K(t)=[(A+tI)^{-1}]_{03}$. It is strictly positive: expanding the inverse of $(8/3+t)I$ minus the ring adjacency counts positive walks, including the three-contact path. Source and receiver are three contacts apart. The entries of $CA,CA^2,I,A$ between them vanish, including for a different contact gain at every site. The resolvent identity then gives
$$
H_1=\int tK(t)\rho(dt),\qquad H_2=\int t^2 K(t)\rho(dt).
$$
Even a prompt response extending one contact cannot affect $H_1$. More distant prompt terms, arbitrary mode-dependent weights or different currents require independent calibration. This extends the [two-mode support theorem](../README.md) to a measured local subtraction.

An exact $H_1=0$ excludes **all coupled positive-$t$ weight** under these premises. For $H_1>0$, $H_2/H_1$ measures a weighted mean of $t$. It equals the squared-mass parameter of a single positive pole. A mixture with $t=1/6,1/2$ and equal contributions to $H_1$ also gives 1/3. Two readings do not determine the width of a spectrum. Use joint uncertainty bounds and a strictly positive lower bound on $H_1$ before forming a ratio.

If the independently isolated positive sector is a charged-lepton pair continuum with timelike invariant thresholds $t\ge 4m_\mathrm{light}^2$ in calibrated units, then $m_\mathrm{light}\le\frac12\sqrt{H_2/H_1}$. This inequality needs no absolute current gain or recoil on an individual lepton. Isolate competing channels, including bound states and other radiation, before transferring it to the electron. The added weight in the positive control has a measured cause in the boundary loss. The native null on the original mounting would exclude a coupled massive pair continuum in this particular spectral reading even with the prompt local contribution. The identity of the current with a physical electromagnetic channel remains open. [Pair threshold and source qualification](../PAIR.md)

Run `python3 -IBS read.py` for the recorded comparison. Run `python3 -IB acquire.py` with the simulator dependencies to reacquire all three mountings.
