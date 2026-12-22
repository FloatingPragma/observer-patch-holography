# Neutral phase of the compensated scalar echo

The matched scalar echo has a neutral direction with exactly zero response. A rotated scalar coupler yields the same sharp scalar click rate of $1/6$ and lifts that null on the same compensated X preparation. The complete joint record distinguishes the two. Retaining only the original charge address would instead report zero response in both arms. [Executable replay](__main__.py) · [Observer receipt](receipt.json) · [Finite implication](NeutralEcho.lean)

## A common booking and independent references

Replay owner 6,396,870 at ports 8 and 9. The archive check verifies 1,488 original sign bits and 240 terminal bits through sweep 1,000. The booked bytes are `e9`, `41` and `70` at sweeps 1, 2 and 1,000. The X launch and clear reference differ by one measured Coulomb unit. The full supplied exchange gives the opposite address, X tag and matching compensating link reading with probability one in both directions. The scalar instrument uses the independently calibrated collective trace and the oblique spectator $(X+Y)/\sqrt{2}$. Keep both scalar and X tag outcomes on each compensated address. [Archived observer words](../posted_charge_memory/README.md) · [Charge doublet and its reference](../charged_address_doublet/README.md) · [Independent collective trace](../collective_scalar_clock/README.md)

On separate sharp-address copies, use real and quadrature Ramsey phases to calibrate the two supplied neutral commands $W$ and $Y$. With $Q_L$ and $Q_R$ the two unit mark readings on the compensated code, choose $W=(Q_R-Q_L)/2$ for a left launch and its negative for a right launch. The total-mark direction is $Y=(Q_R+Q_L)/2$. At setting $\pi/3$, the command $Y+W$ gives dark probability zero on the launch address and $1/4$ on the opposite address. The reversed command $Y-W$ interchanges those probabilities. These calibrations use sharp reference copies before the echo comparison. [Scalar echo protocol](../weak_scalar_record/README.md)

## Hold both addresses through the neutral readout

A balanced dressed exchange, scalar coupling and inverse exchange produce the echo. A separate copy measures the opposite-address fraction $p$. The sharp-address phase calibration predicts the two dark fractions $p/4$ and $(1-p)/4$ on fresh echo copies. Compare them with the joint phase, compensated address, scalar and X counts. The matched coupler, coherent undo of the rotated coupler and replay without the supplied dressed exchanges each give $p=0$. The rotated arm gives $p=1/9$. In this arm the joint equal-command dark, opposite address with compensated flux, scalar flag and X rate is $1/288$.

At held sweep 1,000, four synthetic banks across the two directions have 1,048,576 offers per setting each. The rotated arm gives equal-command dark fractions from 0.027634 to 0.028172 and 3,625 to 3,703 joint events per bank. The other arms give zero equal-command dark events. The simultaneous 99% sampling radius for the compared probabilities is 0.002339 within the supplied instrument model. Postselecting the launch address in the rotated arm would discard $1/9$ of the echo, including every equal-command dark event. The exact calculation and both independently seeded sampling streams use the same archived prefix and suffix.

## Finite consequence

For neutral command strengths $w,y$, the measured address weights give squared response $[(1-p)(y-w)^2+p(y+w)^2]/4$. The Lean lemmas verify the matched kernel $y=w$, the rotated trivial kernel and the bound $p(w^2+y^2)/2$ when $p\leq 1/2$. The rotated setting thus has minimum neutral response $1/18$ on unit commands. Together the calibration and held comparison establish the neutral kernel on this prepared compensated code. The archive fixes the source and transported comparisons. The dressed exchange, scalar coupling and neutral phase controls are supplied. To invoke the electroweak mass form on native records, the physical weak and hypercharge directions, nonzero vacuum and gauge-covariant kinetic term still need measurements on that construction. [Electroweak mass and stabilizer theorems](../../../../../../../../Lean/Screen/ElectroweakBreakingComposition.lean)

Replay from the RER root.

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.boson_search.scalar_neutral_echo
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/boson_search/scalar_neutral_echo/NeutralEcho.lean)
```
