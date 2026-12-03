# Weighing three colour stocks on a triangular face

In a two-cell collider chamber, three prepared colour stocks on neighbouring interior ports have a **colour-singlet line at 79.302415 exchange units**. The lowest independent singlet-compatible pair plus single costs **108.008195** in copies of that chamber. The registered seam meter gives **79.4925–79.5058** for the mean of the localized singlet preparation across six fixtures. The ground line is a spectral calculation. The mean is an observer readout on fresh replicas. [Seam counts and spectrum](colour-binding.json) · [Executable and independent three-label check](colour_binding.py)

## Source, reference and meter

Each chamber contains the twelve ports of a registered source and the twelve of its booked partner, their sixty internal links and their shared gateway. Other external links are held closed. The six source addresses come from two Level 13 and four Level 202 birth fixtures. Their two-cell geometries are isomorphic. Each energy is referred to an all-vacant chamber of the same geometry, which gives zero on every seam. The native strict birth supplies two weak stocks. Introducing colour stocks, measuring their total colour and selecting a triangular preparation are collider operations. [Registered source fixtures](../openwave/row_01/collider_field.py) · [Native strict birth rule](../SPEC.md)

For each seam $ij$, measure the squared difference of the two load numbers and the antisymmetric exchange outcome. The energy meter adds their expectations with the registered weights
$$
H=\sum_{ij}\left[8(n_i-n_j)^2+\tfrac12(I-S_{ij})\right].
$$
It measures 65,536 simulated trials per seam and preparation. All 48 estimated seam sums have a simultaneous 99% sampling error bound of 0.0324 exchange units. The one-, two- and three-stock sector dimensions are 24, 276 and 2,024. The solver checks each eigenpair residual and separately applies whole-stock swaps in an ordered red–green–blue basis to recover the localized singlet’s first two moments. A vacuum reference and signed energy meter are specified on this construction. A rest mass in MeV also needs a common physical clock and a rest-frame dispersion measurement.

| Preparation | Total colour $C_2$ | $Q/e$ | Local mean energy | Lowest chamber energy |
|---|---:|---:|---:|---:|
| One colour stock | 4/3 | +1/3 | 42.5 | 40.152406 |
| Adjacent antisymmetric colour pair | 4/3 | +2/3 | 69.0 | 67.855788 |
| Triangular colour singlet | 0 | +1 | 79.5 | 79.302415 |
| Same ports, three red stocks | 6 | +1 | 76.5 | 76.285385 |
| Three separated interior ports, same singlet | 0 | +1 | 127.5 | 79.302415 |

The separation trial is another preparation in the same spectral sector. Its energy distribution changes. The chamber’s spectral minimum stays the same.

## How the bound follows from readings

Three mutually adjacent ports of degree five have nine links to vacant ports and three links between occupied ports. Each boundary link has squared load contrast one and antisymmetric probability one half. The normalized antisymmetric red–green–blue word has probability one on each internal antisymmetric comparison. Its localized energy mean is $9(8+1/2)+3=79.5$. Its spectral variance is $9/4$, since each of the nine outward single-stock hops gives an orthogonal outcome of squared amplitude $1/4$. Eight total colour currents annihilate this internal word. Each constituent has electric reading $+1/3$ in the adopted calibration.

On any intact chamber with minimum port degree five, a single stock costs at least 40. Two stocks on distinct ports have at least eight occupied–vacant links and cost at least 64. These inequalities use the nonnegative exchange term. An independent pair plus single therefore costs at least 104, and three independent singles cost at least 120. The one-sided variance inequality puts at least **99.6265%** of this triangular singlet preparation’s energy weight below 104. It establishes binding relative to these independent channels on the stated vacant reference. Physical hadron assignment also needs a source channel, spin, propagation and measured colour dynamics in the same physical preparation.

## A colour readout starting from independent stocks

Three individually prepared colours red, green and blue suffice. A collective measurement of the total squared colour current decomposes this input into a singlet ($C_2=0$, probability $1/6$), the two octet copies taken together ($C_2=3$, probability $2/3$) and a decuplet ($C_2=6$, probability $1/6$). For example, at source 1,002,002 the meter reported 10,917, 43,649 and 10,970 of 65,536 trials. The corresponding conditional energy measurements were 79.4965, 78.0002 and 76.4927 exchange units.

On this occupied triangle, $C_2=3I+\sum_{i<j}S_{ij}$, using $\mathrm{tr}(T_aT_b)=\delta_{ab}/2$ for the eight fundamental generators. The seam meter therefore predicts the conditional mean exactly as $79.5-C_2/2$. This is an explicit relation between a shared colour measurement and an energy difference. The attraction principally comes from reducing the number of links to vacancies. Even the three-red configuration binds, and the decuplet on this face costs less than the singlet. These measurements leave the colour-confinement and quark-flavour hypotheses open. The physical Standard Model quotes light-quark masses in a specified renormalization scheme. A chamber binding energy alone cannot fix those individual masses. [PDG quark tables](https://pdg.lbl.gov/2026/tables/rpp2026-sum-quarks.pdf)

## Does the information in the colour record weigh the excitation?

Use the unselected red–green–blue preparation as the common reference for the **same total-colour instrument**. Its three outcome probabilities are $(1/6,2/3,1/6)$. The relative entropy of a definite outcome against this reference is $-\ln p$. The singlet and decuplet therefore carry exactly the same record information, $\ln6=1.79176$ nats, and their measured energies differ by three exchange units. At source 1,002,002, inserting the measured reference frequencies gives 1.7923 and 1.7874 nats respectively. An observer who reads the internal odd-exchange clicks can distinguish the two energies. The spatial sharp-load readings are identical. This directly excludes energy as a function only of the surprise of this shared colour outcome. The OPH hypothesis concerning regional entropy against the physical vacuum uses a different reference and observable. [Measured counts and relative-entropy readings](colour-binding.json) · [OPH regional entropy test](../openwave/row_02/ENTROPY_MASS.md)

## Release across the birth gateway

In the isolated two-cell chamber the partner can receive a fragment. At source 1,002,002, the partner counted 52 fragment arrivals in 67,108,864 preparations at exposure eight. The probability that all three stocks arrive together is exactly zero at every exposure. The experiment supplies a separate reflection witness for all twenty triangular source faces on each fixture. The reflection fixes the shared mouth, preserves every exchange and contrast, and fixes every receiver port. It interchanges two of the three source-face corners and reverses the sign of the antisymmetric colour input. A receiver outcome with all three stocks on its own ports has positive reflection parity. The transition amplitude between these two parities vanishes. A nontriangular singlet control gives a nonzero three-stock transition at order ten in the same chamber. The full observer network has additional gateways. [Multi-gateway release and closed-chamber controls](COLOUR_RELEASE.md)

Run from the RER root with the sibling collider checkout.

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.particles.colour_binding --verify
```
