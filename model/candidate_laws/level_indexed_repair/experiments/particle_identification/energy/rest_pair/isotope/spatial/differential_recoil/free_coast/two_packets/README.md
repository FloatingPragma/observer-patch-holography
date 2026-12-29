# Two distinguishable free packets reverse under one grating

Ada and Bea could distinguish the two preparations *before either moved*. Removing their common carrier and recombining each launch with its mirror sent the first into the even port and the second into the odd port. Each occupied port read 8,388,607 counts out of 8,388,607. Both launches used the same 63 interior bins, chamber, carrier and pulse. Both observers decoded the following full-pulse readings on complete Level 4 and bounded Level 202. The two coast velocities are centroid displacements per chamber dwell. [Paid books](books.json.gz) · [Exact interval reader](read.py)

| Launch | Incoming velocity | Outgoing velocity | Delivered Fourier momentum change | Finite inertia, impulse / velocity change |
|---|---:|---:|---:|---:|
| Mirror-even | −3.11768727 to −3.11767955 | 3.11767955–3.11768727 | 6.28312297–6.28313069 | 1.00765767–1.00766140 |
| Mirror-odd | −3.10641865 to −3.10641094 | 3.10641094–3.10641865 | 6.28293987–6.28294759 | 1.01128350–1.01128726 |

The second finite inertia exceeds the first by **0.359456%–0.360201%**. The grating shifts both Fourier distributions by the same 512 ports. The actual populations crossing the signed analyzer's upper edge differ: 20,357 and 81,487 counts at gain $2^{35}$. Subtracting the momentum carried across that branch gives the two measured impulses above. The closed grating preserves each velocity. The half grating stops both. In each interior coast the three momentum words agree and both half-coast displacements agree within resolution. Moving either launch beside the wall produces a momentum change greater than five before any pulse. [Grating and wall calibration](../README.md)

### Predicting the second response from the first

On identically prepared launch copies a one-bin interferometer separately read the real and imaginary parts of the demodulated nearest-neighbor coherence $C=\sum_j\bar f_j f_{j+1}$. Its real parts were 8,378,503 and 8,348,214 counts at gain 8,388,607. Both imaginary readings were zero. In the calibrated nearest-neighbor chamber the centroid current is $2|H_{j,j+1}|h\,\mathrm{Im}\sum_j\bar\psi_j\psi_{j+1}$, where $h=1/16$. Reversing the carrier from $-\pi/16$ to $+\pi/16$ therefore predicts a velocity change proportional to $2\sin(\pi/16)\,\mathrm{Re}\,C$. The common coefficient is 16. The individual data imply 15.99996809–16.00001149 and 15.99997870–16.00002225, respectively.

Even without inserting 16, the first velocity change times the ratio of the launch coherences predicts **6.21281627–6.21283461** for the second. The second measured interval is **6.21282188–6.21283730**. For the finite walls, the derivative of the complex nearest-neighbor coherence during a coast is bounded by $128(p_{\rm left}+p_{\rm right})$ from the shift commutator. The launch aperture bounds the total wall population by $4\times10^{-14}$ throughout the two dwells. Multiplying by the coefficient 16 and integrating bounds the resulting error in the difference of unit-dwell velocities below $10^{-9}$. [Aperture proof](../WALL.md)

Combining that forecast with each packet’s *pre-kick* branch-edge population predicts a second/first inertia ratio of **1.00359690–1.00360236** before using either momentum jump or the second trajectory. The independently scored ratio is **1.00359456–1.00360201**.

### A wave clock predicts both inertias independently

Ada and Bea also measured the frequencies of two stationary waves in this same free chamber. In the calibrated nearest-neighbour dispersion, their difference fixes the coefficient $K$ independently of either packet's trajectory. In chamber action units the inverse low-momentum curvature, $1/(Kh^2)$, is **0.9999999977–1.0000000025**. It is common to both launches. Combining the two frequency readings with each launch's one-bin interference, grating standard and pre-kick branch population gives absolute finite-impulse inertia forecasts of **1.00765859–1.00765885** and **1.01128579–1.01128605**. Both fall wholly inside the respective recoil measurements. The forecast uses neither packet's position changes nor either measured momentum jump. The common band curvature is distinct from the finite-kick response of a prepared envelope. [Two stationary frequencies](../../../../../../../../energy_closure/free_modes/phase_drift/README.md) · [Cross-check and interval calculation](waves.py)

This measures two distinguishable packet responses with one kinetic coefficient and one governing dispersion. It gives a concrete way that a resolved difference of finite inertias can arise from preparation alone. The phase evolution, recombination, position and Fourier instruments are supplied chamber operations on repeated, matched preparations. Identifying either response with an unmounted repair excitation or a distinct particle species requires a further link. [Plan](PLAN.md) · [Acquisition](acquire.py)

Run `python3 -I -B -S read.py` from this directory to verify the books with the standard library. With the repository scientific environment, `python -I -B acquire.py` reacquires both mounts. The first-mode legacy books also match the original archive record for record.
