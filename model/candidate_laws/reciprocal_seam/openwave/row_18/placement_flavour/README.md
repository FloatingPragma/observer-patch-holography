# Can three placements of a weak constituent distinguish quark flavours?

Four Level 1 observers can distinguish two preparations with the same zero total charge and the same colour singlet. At station 5, an ordinary booked exchange with station 7 interchanges their measured signatures. Thus the difference is reproducible and belongs to the phase between three possible placements of the weak constituent. This particular threefold multiplicity cannot identify conserved down, strange and bottom flavours under the tested exchanges. [Exact readings and simulated counts](readings.json) · [Acquisition and finite algebra](measure.py)

## The neutral preparation and controls

On the released Level 1 sphere, owners 2, 5 and 7 have retained, independently referenced singles on an enrolled path. Owner 21 is the first additional retained single adjacent to either of the two initial colour sites. It is a neighbour of 5. On fresh copies prepare three distinct colours at 2, 5 and 21 and a charged lower weak stock at 7. The four charges sum to zero. The colour readings are +1/3 each and the weak reading is −1, in units of the elementary charge. Repeat with the neutral upper weak stock, giving total charge +1. Within the first three owners the same components carry −1/3 and +2/3 respectively. These are the two-colour candidates of the existing quark dictionary with a common colour spectator. [Earlier charge, colour and weak comparisons](../../../particles/standard_model/QUARKS.md) · [Level 1 path and enrolled exchanges](../../row_13/grouping_records/EXTERIOR.md)

On a sharp, distinct-colour input, the alternating comparison on 2, 5 and 21 accepts with probability 1/6. Given that herald, the alternating comparison on 2, 5 and 7 accepts with probability 1/3. Each comparison coherently combines the six orders with their signs and includes the electric writes. In the resulting preparation the weak stock can be at any of 2, 5 and 7 with probability 1/3. At each such placement the three colour stocks occupy the exact determinant singlet. The receipt checks all 18 joint material/link words. A separate copy can establish the singlet by always finding three distinct colours in the native and Fourier colour bases. This last implication is the finite two-basis theorem on the conditional colour register. No colour measurement precedes the phase read on the same copy. [Singlet test and theorem](../../row_13/grouping_records/EXTERIOR.md#which-alternating-signs-can-observers-actually-identify)

The archive supplies the homes and enrolment. The label preparation, coherent alternating selectors, local electric phases and exchange-sign reader are commissioned. Their Born probabilities are exact for this instrument. The reported pointer samples are generated independently from these probabilities. Direct signed seam reads would record which placement occurred. The experiment retains the link coherences until the comparison. [Registered electric write and declared apparatus](../../../SPEC.md)

## One reader separates the two phases

Start from the accepted preparation. Apply the same local phase to the flux on 2–5 and 5–7. Prepare either a positive or a negative one-third turn per unit of flux in thirds of the elementary charge. The three possible weak positions acquire phases separated by +120° or −120°. All individual charge and colour statistics agree, including every product of type-preserving local analysers and sharp link readings. Without a further phase, both adjacent exchange-sign meters give an odd result with probability 1/2 in both preparations.

Now turn only the 2–5 link by a quarter turn per unit of charge contrast, then read the odd result of a full joint matter/link exchange on 2–5. For the lower weak branch the charge contrast with a colour is four thirds, so this setting is a sixteenth of a turn per stored third. For the upper weak branch it is a quarter turn per stored third.

| Weak placement phase | Near dial forward | Near dial reversed | Exchange 5–7 first, then read the forward near dial |
| --- | ---: | ---: | ---: |
| +120° | 0.377992 | 0.955342 | 0.955342 |
| −120° | 0.955342 | 0.377992 | 0.377992 |
| Placement recorded and then left unread | 2/3 | 2/3 | 2/3 |

For the neutral four-owner source, 256 fresh simulated copies per cell gave 102, 243 and 243 odd outcomes in the positive-phase row and 236, 87 and 104 in the negative-phase row. The third column was predicted by the reversal of the three placement phases under a single far exchange. All three choices of the initial colour pair in the isolated three-owner source give the same probabilities. Holding the **unscaled** upper dial on the lower branch gives 1/2 for both phases, because each possible written flux differs by four thirds and the dial turns through a full revolution. With exact calibration and either of the two coherent sources, ten independent forward reads suffice to label the high-probability source when at least eight are odd. The two conditional error rates are 0.84345% and 0.82947%. A phase randomized between copies is another preparation with its own frequencies.

To derive the result, label the three positions by j = 0, 1, 2 and absorb the alternating signs into the three basis vectors. The joint 2–5 exchange is minus the transposition of positions 0 and 1. On a tree the two electric writes are fixed by the end charges. If d is the colour-minus-weak charge in thirds, the near flux change is −d at position 0 and zero elsewhere. The sum of the near and far flux changes is d(j−2). Hence a source phase k/3 per third gives successive placement phases 2πk/3 for d = 1 or 4. A near dial of t turns per third gives

```text
P(odd exchange at 2–5) = 2/3 + cos[2π(dt + k/3)]/3.
```

The two nontrivial calibrated probabilities are (4 ± √3)/6. The raw calculation in the replay independently applies every booked exchange to the labelled material and oriented seam words, then checks the three-position formula. Physical phase errors, incomplete erase of which-placement records and detector inefficiency would need their own calibration.

## What the label follows

On each fixed internal colour and weak component the multiplicity space has three placement directions. A label operator invariant under both native full exchanges must commute with the transpositions (01) and (12). Conjugation permutes its matrix entries. All diagonal entries must therefore agree, and all off-diagonal entries must agree. Its possible sharp invariant sectors are the alternating line and its two-dimensional complement. Adding the local reading of whether site 2 contains the weak stock forces the common off-diagonal entry to vanish. The surviving label operators are scalar. The replay computes both commutants directly from the dressed exchange matrices, obtaining dimensions two and one.

This excludes **three protected flavours carried solely by these three placements**. It leaves the positive discrimination of the two phase preparations intact. It also explains why their signatures can be exchanged by the same booked transport that respects the total charge and leaves the colour singlet intact. A flavour that survives the relevant production and propagation operations could involve other matter, a further internal or spatial degree of freedom, or distinguishable daughter records. The present experiment measures no decay, mass splitting or species-specific production. OW-18 stays Open, and the individual quark-generation assignments remain tied. [Flavour premise and meson criterion](../../solutions/row_18.md) · [Earlier family-label theorem and its domain](../../premises/family_label/README.md)

Release `20261203-electric-seams-v1`. Level 1 run manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`, archived sphere SHA-256 `7d8e08e1537ba838aebe0c90dc107acd0b1048e784758bcff4c1a42f4b3c0a1e`. From RER, with the optional mounted run manifest supplied, run

```sh
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam.openwave.row_18.placement_flavour.measure --verify \
  --manifest '/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations/level1/manifest.json'
```
