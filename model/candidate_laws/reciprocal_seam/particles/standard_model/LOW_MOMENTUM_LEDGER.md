# Does low-momentum preparation recover a real-valued recoil ledger?

Small incoming translation bins do not guarantee a small outgoing momentum in either of the two Level 13 collision controls. A displacement-and-clock calibration gives no resolved violation inside a restricted low-bin window, but many untrimmed outputs leave that window. The ordinary signed sum also fails on events free of the ambiguous Nyquist bin, even when the side contact is already open at release and its initial work contribution is zero. These are guide comparisons. A physical ruler and a native recoiling reference remain necessary to weigh the material. [Joint events and displacement and clock readouts](low-momentum-ledger.json)

[Follow-up with source filtering and an independent echo survey](NARROW_OPEN_RELEASE.md)

## Separate displacement reference

Use the previous 18- and 30-port collision circuits, the weak singlet bound band, colour reference and explicitly supplied movable side contact. Each rail receives a position read independently of the output momentum Fourier detector. The annular coordinates are supplied fiducials. Their units are laboratory comparison units, with no native radar or proper-length attachment. For the bound pair the position detector reads the actual adjacent occupied weak ports and preserves the count of rejected nonadjacent outcomes. For the colour and support the detector reads their respective positions. [Support hardware and archived provenance](SUPPORT_RECOIL.md)

Prepare a two-mode fringe using modes $j-1$ and $j+1$ on each rail. The signed position-count comparison $z(t)=\sum_x p_x(t)e^{4\pi ix/N}$ gives the displacement through $\arg[z(t)\,\overline{z(0)}]$. Its time denominator comes from a separately acquired material-hand phase record on the viewing side, compared against a source-side hand. The phase checkpoints resolve wrapping of the hand. These clocks measure prepared exchange duration. They do not identify proper time. The values $\hat v_j$ use only location and hand records, without fitting the energy of the outgoing pair. The calibration scale on each rail is the half difference of its measured velocities on the two opposed unit launches. The test compares the sum of $\hat v_j$ divided by the corresponding rail scale to the predicted incoming value, allowing 0.1 calibration bin beyond the propagated detector intervals. This is an explicit low-band momentum candidate, not a definition of physical momentum.

## Recoil without deleting failed events

Start with the pair in the zero bin, the colour reference in a signed bin $+1,-1$ or $+2$, and the support in bin zero. Enforce physical exclusion before starting the clocks. The joint receiver interrogates the bound pair, the colour and the support on three distinct Fourier banks on the same preparation. It records any branch outside the bound detector as an explicit outcome, and separately measures the cyclic sum of the complete material and support. Neither momentum bank obtains its reading by subtraction. We retain wrap outcomes. The only exclusions in the ordinary signed-comparison column are explicit Nyquist ambiguity and failure to resolve the complete bound capture. The denominator remains all 2,097,152 simulated starts in that bank.

| $+1$ launch condition | Ordinary signed-sum failures, 18 / 30 ports | Displacement-ledger failures outside the 0.1 allowance, 18 / 30 ports | Intact and all three bins at most 2, 18 / 30 ports |
|---|---:|---:|---:|
| At the source, after exclusion | 0% / 0% | 7.16% / 3.54% | 92.80% / 94.72% |
| Side contact held | 0% / 0% | 6.81% / 7.88% | 62.14% / 75.70% |
| Side contact switched on at launch | 0.424% / 0.284% | 17.19% / 12.44% | 41.81% / 55.40% |
| Eight-step opening | 0.283% / 0.161% | 17.27% / 12.13% | 44.41% / 56.82% |

With the strictly low outgoing window, the $+1$ measurements show no resolved violation of the displacement-ledger tolerance. This restriction would retain less than 57% of the ordinary open starts, and changes the sampled ensemble. The switches book work into the comparison. The stepped protocol reduces the calculated mean switching work from 1.417 to 0.731 exchange units and from 0.850 to 0.371 on the two fixtures. It is not an adiabatic limit. [Earlier side-contact work and modulo recoil test](SUPPORT_RECOIL.md)

## Already-open check

A separate $+1$ source has a smooth depletion at the attachment port on every relative positioning of the mount. It starts in the exact kernel of the active side interaction. Prepare the mask before the experiment and keep the side operator constant throughout the measured release. There is no opening work. This changes the source wave and broadens its independent support spectrum, so we measure that spectrum afresh and compare to a matched closed-contact run on the same preparation. Approximately 81% and 87% of those source records are intact inside the low window. The matched closed runs give 0.092% and 0.0098% ordinary signed-sum failures. The already-open runs give **0.215% and 0.0670%**. After accounting for fragments, only 31% and 48% of the two open release cohorts are both intact and entirely inside the low window. The modulo ledger continues to close exactly. Switching work is not necessary for these ordinary-momentum failures.

The experiment rules out a stable **untrimmed** additive identification of these particular apparatus readings under the tested low-mode preparations. It also identifies a conditional window that can be used to calibrate an approximation. The open question is whether a native release keeps a narrow angular momentum spectrum and has an independently measured spatial impulse on a proper observer ruler. These data provide no such momentum or physical rest energy. [Prior clock and ruler limits](../../spacetime/DISTANCE_RECOIL.md)

Replay from the RER checkout.

    OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -m model.candidate_laws.reciprocal_seam.particles.standard_model.low_momentum_ledger --verify
