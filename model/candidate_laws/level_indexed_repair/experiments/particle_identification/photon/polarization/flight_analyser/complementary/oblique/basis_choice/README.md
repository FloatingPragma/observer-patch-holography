# Can recalibration recover the halfway photon probabilities?

**It can recover both angular tables by changing the source mixture. That change predicts a separate reading at the catcher.** With the mixing weights below, the two trial selections each pass their favoured linear poles on 239/280 of the exposure weight (85.357%). Choose Z or X with equal probability and randomize its two signs equally. On one arrival the catcher identifies the chosen basis with probability 99/140 (70.714%). The next station still identifies it with probability 169/280 (60.357%) on its first receipt. All three are exact, retrospective reweightings of native books on complete Level 1 and bounded Level 202. They use no new releases or rejected science trials. [Underlying preparations and receipts](../README.md) · [Exact replay](read.py)

**The independent calibration test (2a).** Randomize equally between the two signs of a given polarization basis, and conceal both the sign and basis labels from the receiver. In the ideal single-photon polarization description the equal mixture in either orthonormal basis has density matrix \(I/2\). Matching frequency, timing, spatial modes and other source tags is essential to this comparison. A detector with access to such tags could distinguish the preparations even for real photons. [Photonic state tomography](https://research.physics.illinois.edu/QI/Photonics/papers/My%20Collection.Data/PDF/Photonic%20State%20Tomography.pdf)

### A sharp constraint on these preparations

Keep the eight enrolled signals and their measured sharp linear signs \(z,x\in\{-1,1\}\) at the catcher. Allow arbitrary new mixing weights for each pole. Let \(U,V\) be the resulting full ticket distributions after equally pooling the signs of the Z and X basis respectively. A common decision has a pass probability \(q_i\) for ticket \(i\), independent of the nominal source. For two new settings define \(S_+\) as the sum of the Z and X pass contrasts at the first setting, and \(S_-\) as the Z contrast minus the X contrast at the second. Each contrast is the pass rate on the positive source minus the pass rate on the negative source.

The two contrasts together obey
\[
 S_+ + S_- \ \leq\ 2+2\,{\rm TV}(U,V).
\]
Indeed \(S_\pm=2\sum_i q_i^\pm(z_i U_i\pm x_i V_i)\). The signed coefficients in either sum add to zero, so each sum is bounded by \(\sum_i |z_iU_i\pm x_iV_i|\) after the factor of two is included. Adding the bounds gives \(2\sum_i\max(U_i,V_i)\), as claimed. The optimal chance of guessing the basis from one ticket at equal priors is \((1+{\rm TV})/2\).

The ideal settings at physical angles \(+22.5^\circ,-22.5^\circ\) from Z each give \(S_\pm=\sqrt{2}\). Matching both therefore lets the catcher identify the random basis at least **\(1/\sqrt{2}\)** of the time. With an absolute error allowance \(\epsilon\) per linear pass probability the bound is \(1/\sqrt{2}-2\epsilon\). If the pooled tickets agree exactly, at least one linear pass rate must miss by \((\sqrt{2}-1)/4\). This applies to any common, possibly stochastic, decision on these measured sharp-sign tickets with all trials in the denominator.

### What the receivers can actually read

Leave the reference AB fixed. On its second credit the catcher reads a single-origin or a three-origin science ticket. Let \(y\) be its calibrated circular sign. All eight sign triples occur, and the product \(zxy\) is positive exactly on the four single-origin tickets. At Level 202 the same scoring rule runs at stations 33360898 and 33363973 on two flights. The source dates its departures on pilot ticks 1 and 4. The science-off controls have no credit-2 science ticket. The separate downstream observer sees the union of science and reference marks on its first receipt.

Within each pole select only tickets with its measured sign. Assign each of its four marks weight \((1+t zxy)/4\) for a Z source, \((1-t zxy)/4\) for an X source and \(1/4\) for a Y source. This preserves all six original pole comparisons on all three measured axes. For each bisector \(d=\pm1\) read \(z\) when \(z=dx\), and \(xy\) otherwise. Both decoders use the catcher's actual science ticket. Their favourable linear pass probability is \((3+t)/4\), the opposite pole gives \((1-t)/4\), and either circular pole gives \(1/2\).

| Supplied source bias | Favoured linear pass, both settings | Which unpolarized source, catcher | Which source, next station |
|---|---:|---:|---:|
| 0 (original equal weights) | 3/4 | 1/2 | 1/2 |
| 29/70 | 239/280 | 99/140 | 169/280 |

Choosing \(t=\sqrt{2}-1\) would give the ideal two angular tables and saturate the basis-guessing bound. The rational example approximates this choice by design. At the catcher a single-origin receipt votes for Z and a three-origin receipt for X. At the next station the two extreme union sizes distinguish the sources and the three-mark union is tied. The reader checks all six fixed reference masks there. The angular match arises from the selected source weights and ticket decisions. An independently prepared signal and physically oriented analyzer would have to return the angular probabilities while passing the unpolarized-source comparison within detector resolution.

Run `python3 -IBS read.py` for both levels, both flights, the blank checks and the two stations' score tables.
