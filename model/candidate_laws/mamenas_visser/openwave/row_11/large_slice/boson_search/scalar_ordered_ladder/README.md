# Select a commanded charge step by comparing scalar and exchange order

A supplied, link-dressed exchange and a matched scalar coupler let the observer herald either commanded unit step on the original 10M X booking. Both sharp charges enter the test. A scalar coupler with the same sharp click rate can spoil the command. Independent scalar overlap measurements distinguish the mismatch that can be repaired by a signed phase from the mismatch that still produces false commands after any phase correction. [Executable replay](__main__.py) · [Observer receipt](receipt.json) · [Finite phase implications](OrderedLadder.lean)

## Announce the command before reading the charge

Use owner 6,396,870, ports 8 and 9, and sweeps 1, 2 and held 1,000. The replay confirms 1,488 posted signs and 240 terminal bits. The three shared seam bytes are `e9`, `41` and `70`. Transport the original X material and the clear reference by the shared word. The original X-minus-clear Coulomb reading calibrates one unit. The left and right X preparations have corresponding shared link levels zero and one. The terminal observers keep the charge, compensating link, scalar flag and X outcome at both herald outputs. [Archived words](../posted_charge_memory/README.md) · [Compensated charge reference](../charged_address_doublet/README.md)

Write $D$ for the supplied charge exchange including its link step, $C$ for the calibrated scalar-flag instrument and $Z=Q_R-Q_L$ for the signed mark reading. The two coherent order paths are $DC$ and $e^{i(\alpha-\beta Z)}ZCD$ on the one-mark code. The sum herald labels a raise and the difference herald labels a lower. For either predeclared command the other herald is a refusal. Neither terminal charge nor scalar flag sets that label. The common phase $\alpha$ and the address-odd phase $\beta$ are fixed using separate sharp reference copies. Both paths use the posted seam and its suffix before terminal readout. [Independent scalar flag](../collective_scalar_clock/README.md) · [Signed and common phase calibration](../neutral_mark_reference/README.md)

For normalized scalar outputs $L,R$ measured on the sharp starts, let $\gamma=\langle L,R\rangle$. The wrong-command probabilities on left and right starts are respectively

$$
 \frac{1-\operatorname{Re}(e^{i(\alpha-\beta)}\gamma)}{2},
 \qquad
 \frac{1-\operatorname{Re}(e^{i(\alpha+\beta)}\overline\gamma)}{2}.
$$

The two count banks each measure both quadratures and freeze their phase correction before counting the joint herald and charge outcomes on fresh simulated offers. Each setting uses 1,048,576 offers. The simultaneous 99% radius is 0.002370 in the compared probabilities. The independently measured wrong-command forecast propagates the two quadrature errors to $\sqrt{2}$ times that radius before comparison with the fresh count.

## Use the refusals and both input directions

With matched scalar records, the rise herald accepts every left launch and the lower herald accepts every right launch. The forbidden input gives no accepted records for its command. The accepted outcome carries the compensated unit step in the announced direction. The rejected outputs are retained. With the live exchange omitted, the otherwise matched control gives zero crossings on either herald.

The rotated scalar instrument keeps the sharp scalar click probability at $1/6$, as does the matched instrument. Its complete output overlap has magnitude $7/9$, which gives wrong-command acceptance of at least $1/9$ for either input for every phase setting. In the uncorrected rotated arm the held banks give 14,395–14,622 wrong-command events per bank with a scalar flag, X tag and opposite address with its compensating link. The phase controls leave this failure within counting precision.

A supplied $\pi/3$ phase on the right scalar record leaves its complete sharp outcome law unchanged. It gives exactly $1/4$ wrong-command acceptance in each direction before calibration. A common phase correction set from the left reference cancels that error on the left and leaves the right probability near $3/4$. A single signed correction applies opposite phases to the two directions. It yields zero wrong-command records in all four held direction-by-bank batches, with the model probability from the frozen settings at most $1.621\times10^{-8}$ per offer.

## Finite consequence

Equal complete scalar records make the ordered sum and difference the two directional components of the supplied compensated exchange. The unit charge step is a finite consequence for the accepted instrument. A shared scalar phase can leave all sharp counts unchanged while spoiling the step. Lean proves that a calibrated address-odd correction restores both order cancellations when the mismatch is a unit phase. A common correction can align both only when that phase squares to one. When the overlap magnitude is below one, Lean proves the positive lower bound $(1-|\gamma|)/2$ on wrong-command acceptance. [Finite identities](OrderedLadder.lean) · [Charged-current step theorem](../../../../../../../../Lean/Screen/ChargedCurrentDictionary.lean)

The coherent ordering, link-dressed exchange, scalar coupler and phase controls are supplied. The archive gives the transported material references and fixed posted comparison. A native implementation of the directional action, the scalar vacuum and the gauge-covariant kinetic attachment remain open on this construction. [Finite electroweak composition](../../../../../../../../Lean/Screen/ElectroweakBreakingComposition.lean)

Replay from the RER root.

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.boson_search.scalar_ordered_ladder
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/boson_search/scalar_ordered_ladder/OrderedLadder.lean)
```
