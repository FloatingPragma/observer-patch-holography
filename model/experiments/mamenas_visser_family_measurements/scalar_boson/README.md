# Scalar mismatch after a local pulse

Two simulated observers detected a change in scalar seam mismatch two bookings away from a source on aligned material. Their source-on minus source-off readings were **0.20309 and 0.20432** at the second accepted tick. Replaying the stimulated booking settings on the quiet material gave differences compatible with zero. In a separate frequency test, preparations with the same initial scalar profile and identical maintenance bookings produced a constant reading or either of two resolved frequencies. The experiments identify an internal rotation and a spatial response to public feedback. Assigning a Higgs mass requires a propagating neutral spin-zero mode and its production or decay couplings on the same carrier. [Detector counts and clock tapes](results.json) · [Particle assignment](../../mamenas_visser_defect_catalogue/particle_search/FIELD_CANDIDATES.md) · [RER scalar construction](../../../../Lean/Screen/ElectroweakBreakingComposition.lean)

## What travels between two bookings

The cell operator holds a measured setting fixed while it serves each seam. Two independent stocks from each endpoint give three SWAP sign banks $aa,bb,ab$. The signed means yield the squared mismatch $\Phi=\langle S\rangle_{aa}+\langle S\rangle_{bb}-2\langle S\rangle_{ab}$. Its estimate, clipped to $[0,2]$, sets $s=\sqrt{\widehat\Phi}$ for the booking. Fresh terminal banks read the scalar independently. The two labs use separate draws and accepted-bit histories. Each accepted tick serves one oriented seam. The first is $(0,1)$ and the second is $(1,8)$. The near reader compares $(1,7)$ and the far reader compares $(8,9)$. Ports 7 and 9 remain available as untouched local references. [Executable experiment](__main__.py) · [Mamenas–Visser specification](../../../candidate_laws/mamenas_visser/SPEC.md)

| Source-on minus source-off squared mismatch | Lab A, joint 99% interval | Lab B, joint 99% interval |
| --- | --- | --- |
| Aligned material, near after one booking | 0.37224 [0.3492, 0.3838] | 0.37636 [0.3533, 0.3879] |
| Aligned material, far after two bookings | 0.20309 [0.1801, 0.2146] | 0.20432 [0.1813, 0.2159] |
| Aligned material, same stimulated settings on both preparations, far | −0.00008 [−0.0231, 0.0230] | −0.00122 [−0.0243, 0.0218] |
| Isotropic material, native service, far | 0.00233 [−0.0119, 0.0142] | 0.00000 [−0.0115, 0.0115] |
| Isotropic material, half-exchange on both seams, far | 0.04136 [0.0183, 0.0529] | 0.04381 [0.0208, 0.0564] |

On aligned material the reference port reads $|x\rangle$. The launch at 0 is $\sqrt{2/3}|x\rangle\pm\sqrt{1/3}|y\rangle$. Either sign gives squared mismatch $2/3$ to its neighbours. The zero-contrast source-off arm holds all ports at $|x\rangle$. With the source on, the measured $(0,1)$ contrast rotates port 1. Its mismatch with port 8 then selects the next rotation. The far monitor first responds on the second tick. Giving the source-off arm the same public settings rotates its receiver in exactly the same way. Reversing the source sign also preserves the distribution of both bookings. Each lab's local diagonal analyzer distinguished the signs with positive fractions about 0.971 and 0.029. This two-hop protocol transmits the contrast setting and loses that sign.

For isotropic material every background port carries $P_0/3$. Either a pure first-sector source or an isotropic second-sector source at port 0 gives the same incident mismatch $2/3$. At fixed $s$, the native service restricts to a unitary in each sharp sector. Every $P_b/3$ is invariant and the source keeps its purity and sector. A pure first-sector source has squared distance $1+1/3-2/3=2/3$ from $P_0/3$ even after an arbitrary sequence of such turns. The two isotropic sector stocks also retain squared distance $2/3$. Thus every incident seam has mismatch $2/3$ and every disjoint seam has mismatch zero on every booking history, including histories chosen adaptively. The unchanged disjoint readout follows at every finite size on this material. With an added independent half-probability endpoint exchange per hop, the far port inherits the prepared departure with weight $1/4$. The squared mismatch to its isotropic reference is then $(1/4)^2(2/3)=1/24$. The control uses the same measured native booking settings. [Channel and exchange operators](../../../candidate_laws/mamenas_visser/candidate.py)

## What the local frequencies measure

A separate source prepares identical pure stocks on ports 0 and 5 and isotropic first-sector material everywhere else. Only $(0,1)$ is serviced, once per accepted tick. An adjacent spectator seam $(0,5)$ reads the phase accumulated at port 0 against the untouched copy at port 5. Both labs compare all 30 seam mismatches at launch. The three preparations share the full launch profile. A seam with exactly one prepared endpoint has mismatch $2/3$ and every other seam has zero. Independent final readings of the serviced seam also contain $2/3$ for all three preparations. Each lab uses one common frozen booking for all three, with measured squared setting 0.66864 or 0.66839. Thus completed bookings and cumulative booked squared mismatch agree exactly within each lab at every stop.

The registered first-triplet rotation has eigenphases $-g,0,+g$. A single eigenmode gives a constant spectator reading. Equal coherent superpositions of the middle and upper modes, or of the outer pair, give $\Phi_{05}(n)=1-\cos(n\omega)$ with $\omega=g$ or $2g$. The adjacent phase gap determines the launch frame. The reader infers $\omega$ from its own SWAP counts. For pure endpoints, $4p^+_{ab}-3=\cos(n\omega)$. The one-tick bank resolves the range $0\leq\omega<\pi/2$ within the discrete-time convention $0\leq\omega\leq\pi$. The two-tick bank refines the estimate. This method determines a frequency magnitude modulo discrete sampling and assumes the declared two-mode preparation with unit visibility.

| Preparation | Lab A, radians per accepted tick | Lab B, radians per accepted tick |
| --- | --- | --- |
| Single eigenmode | Constant scalar through tick 11 | Constant scalar through tick 11 |
| Middle and upper | 0.44962 [0.44650, 0.45274] | 0.44947 [0.44636, 0.45260] |
| Outer pair | 0.89930 [0.89535, 0.90326] | 0.89878 [0.89484, 0.90274] |

Each oscillatory fit predicts held scalar readings at ticks 5, 8 and 11 within joint counting uncertainty. The stationary control had all positive SWAP signs in its spectator banks. Selecting a transition changes the frequency at identical repair cost. A mass from a dispersion relation needs momentum-resolved propagation, a calibrated clock and a common identification of the pole across receivers. A separate RER experiment times a programmed, coherently routed Interval Echo scalar using an Mamenas–Visser hand. Its spatial shifts and its dispersion belong to that supplied apparatus. [Clocked scalar experiment](../../mamenas_visser/CLOCK_FIELD.md) · [Finite field transfer domain](../../seam_program/CLOCKED_FIELD.md)

## Counts and replay

Each bank has $2^{20}$ trials. The reported intervals have simultaneous coverage of at least 99% under the declared independent draws within each fresh bank, conditional on its booking history. The calculation allocates $0.01/512$ per bound, covering 418 bounds across both labs. The three independent SWAP banks give Hoeffding radius $\sqrt{12\log(2/\alpha)/2^{20}}$ for squared mismatch. On/off intervals subtract the opposite endpoints. The spectral decoder propagates exact binomial intervals on the AB counts and includes all cosine extrema within each held frequency interval. Table intervals are rounded outwards. [Executable tests](test_scalar.py) · [Raw counts](results.json)

```sh
.venv/bin/python -B -m model.experiments.mamenas_visser_family_measurements.scalar_boson --check
.venv/bin/python -B -m pytest -q model/experiments/mamenas_visser_family_measurements/scalar_boson/test_scalar.py
```
