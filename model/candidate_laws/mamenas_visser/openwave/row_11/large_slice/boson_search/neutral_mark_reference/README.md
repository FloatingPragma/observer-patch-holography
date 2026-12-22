# A marked and clear reference for the neutral phase

On the compensated one-mark code, the total-mark phase and a fixed reference phase give identical readings, including the earlier neutral scalar echo. Comparing clear and marked stock at both addresses separates those phases and also tests the sign of the weak direction. All twelve tested native word replays give zero phase in this comparison. Three supplied plates give distinct signed readings. [Executable](__main__.py) · [Observer receipt](receipt.json) · [Finite phase identities](TripletPhase.lean) · [Previous neutral echo](../scalar_neutral_echo/README.md)

## Calibrate the same X booking

Use owner 6,396,870 on ports 8 and 9 at sweeps 1, 2 and held 1,000. The replay verifies 1,488 original sign bits and 240 terminal bits. The shared seam bytes are `e9`, `41` and `70`. The source-minus-clear Coulomb comparison gives one unit for X. The left and right X offers keep the mark and its compensating link at their respective levels throughout the same booked local words. Separate clear offers have no mark and link level zero. Each offer uses a definite charge and field reading in both paths of its comparison. [Archived service words](../posted_charge_memory/README.md) · [Coulomb clock](../../lepton_search/electron_spin_charge.md)

Prepare three copies in the normalized alternating amplitude of the three independently calibrated triplet axes at the tested address. Compare the active word with a bypass that leaves this triplet unchanged. The other address travels through the same booked rotations in both arms. Reading the two real and quadrature Ramsey outputs recovers the complex return amplitude with respect to the bypass. The alternating preparation reads the determinant of the three-axis return. It removes the internal rotation from the comparison while retaining any common phase accumulated by the three copies. The three-copy preparation, coherent bypass and phase analysis are supplied controls. The service settings and rotations come from the replay.

## Separate the common mark response from the addressed sign

The signed weak control uses $(Q_R-Q_L)/2$ with orientation fixed to ports 8 and 9. Its quadrature bright probabilities are 0 for left X and 1 for right X. The total-mark control $(Q_L+Q_R)/2$ gives 1 for either X. Each gives $1/2$ on clear stock. The fixed $1/2$ generator matches the total-mark control on both X offers and gives 1 on both clear offers. The plate angle is $\pi/3$ so the nonzero calibrated generators accumulate signed three-copy phases of $\pm\pi/2$.

Subtract each address's own clear reference before averaging or taking half the right-minus-left difference. At held sweep 1,000, the two independently seeded simulated banks give mean mark contrasts of 0.499381 and 0.500301 for the total-mark plate. The signed weak plate gives signed address contrasts of 0.499232 and 0.499900. The fixed offset gives exact zero in both contrasts. For the posted words the exact bright probabilities are 1 in the real read and $1/2$ in quadrature on every offer. Both held mark contrasts lie within 0.000486 of zero across the two banks. Each bank has 1,048,576 trials per setting. The simultaneous 99% probability radius is 0.002244 and propagates to at most 0.004488 for either linear contrast.

## Finite implication and domain

At the registered $Q_p=0$ setting, the exponent $i\theta H_{e,s}$ on either triplet is real skew-symmetric. Each service factor therefore has determinant one, as replayed at every held appointment. The Lean proof carries this phase identity through any product of such factors. A central phase $z$ on each copy contributes $z^3$ to the retrieved amplitude. With the bypass removed, it has unit modulus and alters no terminal outcome on offers with fixed charge and address. The circuit verifies identical outgoing densities for all four variants in that control. Even a coherent comparison cannot distinguish the total-mark and fixed-offset plates on the one-mark code, where both give the same amplitude. [Posted seam law](../../../../../SPEC.md)

The exact null concerns the fixed-setting posted words on marked and clear triplets. It excludes those words as the source of the measured nonzero total-mark phase in this instrument. The supplied plate demonstrates the measurement with separately calibrated signed and common responses. The clear stock sets a phase reference for the experiment. The physical hypercharge generator on the scalar doublet, a selected nonzero vacuum and the gauge-covariant kinetic action remain premises of the electroweak theorem. [Electroweak action and vacuum](../../../../../../../../Lean/Screen/ElectroweakBreakingComposition.lean)

Replay from the RER root.

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.boson_search.neutral_mark_reference
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/boson_search/neutral_mark_reference/TripletPhase.lean)
```
