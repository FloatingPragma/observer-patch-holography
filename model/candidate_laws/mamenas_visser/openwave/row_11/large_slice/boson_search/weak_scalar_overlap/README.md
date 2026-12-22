# Forecast the signed scalar echo from independent phase records

On the held 10M booking, two supplied scalar operations have identical sharp-address readout laws and unit output-overlap magnitude. Their signed complex overlaps differ. Two independent reference readings predict opposite-address charge probabilities of about 0.067 and 0.933 when the inverse pulse uses a quarter-turn phase setting. The held joint charge and compensated-link counts agree with those forecasts in both directions. [Executable replay](__main__.py) · [Observer receipt](receipt.json)

## Separate the scalar reference and charge echo

Use the archived X material at row 6,396,870 and the code on ports 8 and 9. Verify the 1,488 captured signs and 240 terminal bits. Follow both booked address frames at sweeps 1, 2 and held 1,000. Use independently prepared oblique marked spectators and the earlier calibrated trace reflection. The signed charge pulse and its inverse are supplied coherent operations on the compensated code. Its pulse setting in radians is $\pi(1+n)/16$, with $n$ from the booked negative count. The two laboratories separately measure the actual transfer probability $q$ on copies with the scalar operation bypassed. [Dressed charge code](../charged_address_doublet/README.md) · [Archived scalar echo](../weak_scalar_record/README.md)

On separate sharp-address copies, use the scalar couplers on the same material and flag chart. Let their complete normalized output records have amplitudes $L$ and $R$. Two shared Ramsey settings read the real and imaginary parts of $\gamma=\langle L,R\rangle$. A separate two-specimen SWAP checks its magnitude through the minus probability $(1-|\gamma|^2)/2$. These calibrations use no charge splitter or inverse. The rotated scalar reference gives overlap $7/9$. The phase-only controls put either $+\pi/3$ or $-\pi/3$ on the right branch. Every sharp-address probability remains the same in these two controls, for arbitrary terminal readouts, and the magnitude comparator gives zero minus probability on both. The signed reference resolves the two phases. [Finite sharp-address and echo identities](ScalarOverlap.lean)

## Compare the forecast with the same-event echo

On new copies, split the charge, run the scalar instrument, and undo the split with a calibrated relative phase setting $\phi$. The observers keep the scalar flag, final charge, compensating link and X readout on each offer. The finite amplitude difference gives an opposite-address probability

$$2q(1-q)[1-\operatorname{Re}(e^{-i\phi}\gamma)].$$

The zero-phase setting gives the same one-quarter probability in the two phase-only controls at sweep 1,000. With a quarter turn the two probabilities become 0.06699 and 0.93301. Both departures are strictly distinguished using the two independent reference banks and the joint charge banks. The matched scalar control gives zero at the zero-phase setting. The rotated reference gives one ninth. Ordinary posting without the supplied splitter gives zero signed transfer. All arms close the compensated Gauss read. The source is the original X preparation, and the terminal tag is kept with both scalar and charge outcomes.

Each bank uses 1,048,576 simulated offers per setting. The simultaneous 99% probability radius is below 0.002409. The forecast interval propagates the independently measured splitter probability and the selected Ramsey quadrature before it is compared with the later charge counts, including at the held date. One real projection of the complete overlap is sufficient for a specified echo setting. A second quadrature determines its reversal response. The consequence applies to the prepared coherent coupling on the archived geometry. An independently identified native scalar action and its kinetic attachment to the electroweak representation remain open. [Finite electroweak composition](../../../../../../../../Lean/Screen/ElectroweakBreakingComposition.lean)

From the repository root:

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.boson_search.weak_scalar_overlap
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/boson_search/weak_scalar_overlap/ScalarOverlap.lean)
```
