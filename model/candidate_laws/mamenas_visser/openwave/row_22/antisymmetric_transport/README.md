# Can equal antisymmetric acceptance identify a conjugate colour action?

A prepared two-triplet comparison shows that uniform acceptance can come from a relative 120-degree turn between the two ports. It gives one-quarter acceptance for every antisymmetric input, just like the rate-matched cubic-phase controls. The independent phase comparison separates these cases. On the held archived pair nearest this rate, the three accepted fractions range from 0.24424 to 0.25290. [Replay](__main__.py) · [Observer counts and complete census](receipt.json)

## Compare both marked ports against a common frame

Use all 41 pairs of marked ports on the four archived owners. Reconstruct their separately booked real frame turns on sweeps 1, 48 and 1,000. The reconstruction verifies 96,000 original terminal bits and all four pinned source words. Enrol the pair closest to the one-quarter case at sweep 1 and retain its two later dates. The closest pair at sweep 1,000 is a separate retrospective comparison within the complete held census. The supplied two-port preparations span the three antisymmetric basis states, with one mark at each port. [Archive extraction and original receiver checks](../archive_colour_families/README.md)

Let the two booked turns be $A$ and $B$ in the same input chart. Use a separately supplied common inverse to read the output in the first port's frame. The relative turn is $R=A^{\mathsf{T}}B$. The two-port SWAP-minus sign heralds the antisymmetric output. In its three-dimensional chart the projected action is $(\operatorname{tr}R\,I-R^{\mathsf{T}})/2$. The replay checks this matrix directly by projecting the two-port record. If $c=(\operatorname{tr}R-1)/2$, the acceptance is $c^2$ on the relative axis and $(1+c)/2$ on either perpendicular preparation. The finite identity gives equal rates at $c=1$ and $c=-1/2$. [Finite equal-rate and phase identities](AntisymmetricTransport.lean)

## Read the kept and refused offers

The sweep-1 enrollment is row 7,940,506, ports 1 and 8. Its held axis and perpendicular accepts differ by more than 0.21. The closest held pair is row 7,940,493, ports 3 and 11. Its relative-turn cosine is about −0.49421. That pair nearly reproduces the one-quarter acceptance across all three preparations. The standalone relative-turn control fixes the same axis and supplies an exact 120-degree turn on one port, giving the exact one-quarter law.

A separate coherent bypass reads the real and quarter-turn quadratures of each surviving amplitude. Refused offers contribute zero to either signed mean. The exact relative-turn control has zero imaginary quadrature on all three real probes. Apply a known cube-root phase to both aligned ports and attenuate the signal amplitude by one half on a supplied independent success flag. This control keeps the one-quarter acceptance and gives an imaginary quadrature of magnitude $\sqrt3/4$. Reversing the phase flips that measured sign. Putting the positive phase on just one port also flips it relative to the common positive phase. Both one-port and two-port controls preserve the individual material probabilities. The paired signed read therefore tests phase composition on the antisymmetric code in addition to acceptance. Each of two independent simulated banks uses $2^{21}$ offers per setting and reports every refusal. The simultaneous 99% radii are below 0.001574 for acceptance and 0.003148 for either signed mean.

The prepared common action exhibits the conjugate centre phase, because the same phase supplied to both one-port stocks squares in their antisymmetric amplitude. The held booked pair and the relative-turn control demonstrate that nearly uniform acceptance can also arise from observer frame mismatch. A source-specific native assignment still needs a phase on independently transported matter and its matching representation on the arriving code. [Finite centre characters](../../../../../../Lean/Screen/Z6Descent.lean)

From the research root:

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_22.antisymmetric_transport
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_22/antisymmetric_transport/AntisymmetricTransport.lean)
```
