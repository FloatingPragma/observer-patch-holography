# Which layer did the visitor reach?

**2a · An electric reading.** At a stop on the [seven-site release](axis_words.md), have the two ends of each link agree on its outward reading, oriented from the first index to the second. The holders can report the six active electric readings together, or resolve the position of the single charge and use Gauss on each tree cut. The two complete measurements have the same projectors here. Preserve the neutral alternatives within each position. The holder names and link order are in [the receipt](cell_field.json). No colour turn is used on a moving copy.

**2b · What the homes share.** On the signed survey, the normal coordinate can be read at every such stop. Take the positive sign towards the layer containing 7. The homes at 7 and 1 can independently predict its signed change on a fresh monitored release. The scale and identification of that coordinate with a material normal use the [separate survey](axis_bulk.py). This does not supply a radar length.

## The comparison

Orient the links as 12, 23, 34, 45, 56 and 37. The sum of the charge readings on 2, 4, 6 and 7 is

\[
 B=1-E_{12}+E_{23}-E_{34}+E_{45}-E_{56}-E_{37}
  =1-\left(\sum E_{ij}^2\bmod 2\right).
\]

The fixed exterior supplies one at 7. Every edge crosses this partition, so the parity identity follows over the integers. Only active electric prices, in units of \(1/108\), enter. A single visitor makes \(B\) a bit. Each missing link makes a simultaneous subset of the raw link readings insufficient for this bit on all seven alternatives. The charge at the two ends gives identical readings on the other five links. A derived parity meter could report one bit but its measurement need not resolve the same alternatives as a position stop.

On the surveyed arms \(a,b,a,c,a,-c\), project along the unit normal parallel to \(a-b-c\). With \(h^2=(1-2/\sqrt5)/3\) the projections are \(h,-h,h,-h,h,h\). Height relative to 1 equals \(hB\). For each monitored pair three writes apart the mean signed normal velocity is \(h\mathbb E[B'-B]/3\) in contact lengths per write. The velocity concerns the agreed local schedule only.

| At writes 57 and 60 | Signed change in layers | Chance of layer change | Full mean square range | Centred mean square range |
| --- | ---: | ---: | ---: | ---: |
| Positive current, ash | +.007968 | .503320 | 1.104634 | 1.126566 |
| Negative current, oak | −.006261 | .490229 | 1.080034 | 1.101547 |
| Conditional on 7 at 57 | −.249998 | .249998 | 1.335395 | 1.374984 |

The [binary home scores](axis_charge.json) give the seven probabilities at write 57 from charge words on separate copies. Multiply by the seven conditional signed changes. The simulated theoretical-rate forecasts of both homes agree with direct electric propagation within \(10^{-11}\) across eight preparations. The [reader](cell_field.py) exponentiates the native layers, resolves position at 57 and applies the electric parity at 60. Under the binary experiment's \(2^{51}\) trials per setting and simultaneous counting risk .001 the position allowances times the absolute conditional changes sum to less than .00045 layers. This allowance concerns the forecast. It excludes the separate angular survey and any new target counts.

**Monitoring matters.** For ash compare the two one-stop means on separate releases, with no earlier measurement. The change is −.068307 layers. Resolving position at 57 on the copy measured at 60 reverses this sign. The electric calculation keeps these protocols distinct.

## One independent range would set the scale

Let \(C,F\) denote the centred and full mean squared ranges after normalizing the length of each contact to one. With \(U=\Pr(B'\ne B)\), orthogonality gives \(F=C+h^2(U-C)\). Any \(0\le H<1\) substituted for \(h^2\) gives an alternative chart by taking the unit centred points scaled by \(\sqrt{1-H}\) and appending \(\sqrt H B\). Every edge remains unit. The release gates and electric or charge projectors are identical across these charts, hence so are the probabilities for every schedule of those readings. The signed material survey breaks this ambiguity. Electric price alone cannot even order all ranges. Sites 1 and 5 both cost three units from 7, at centred squared ranges 4 and 7.

An independent mean squared range fixes \(H\) when \(U\ne C\). From 7 the first write gives equal predictions. After **two consecutive writes**, without an earlier reading, the probabilities at 7, 3 and 2 are \(1-q,q(1-q),q^2\) with \(q=(g\sin\omega/\omega)^2,\ g=\pi/4,\ \omega^2=g^2+1/216^2\). The routes are unique. The reader checks all twenty launch columns and their coherences against the native generators. Thus \(U=q(1-q)\), \(F=U+(2+2/\sqrt5)q^2=.973596\) and \(C=U+3q^2=.999989\). An independent absolute error below .013 distinguishes the two. More directly, a measured mean square range \(M\) would give \(d(7,2)^2=(M-U)/q^2\) without assuming either chart, for a detector of the squared endpoint range with calibrated unit step. The turn dot of the two successive steps is then \(d(7,2)^2/2-1\) in a Euclidean material reconstruction. This last inference requires only these two steps. The conversion of that dot to the height of the entire survey also uses its triad symmetry.

## Evidence and replay

Mounted registration checked against release `20261203-electric-seams-v1`, campaign `20261213-v4-r13952-01`, seed 2026120202, Level 202, entry 1235, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. This is deterministic analysis of the balanced simulated follow-up using its registered contact order. [Lean](CellField.lean) checks the cut sum, binary change, split and coefficient uniqueness. From the research repository run

```sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.research.carrier_motion.cell_field --mounted
.venv/bin/python -B -m pytest -q --runxfail -W error -o consider_namespace_packages=true "$k/test_cell_field.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/CellField.lean")
```

Omit `--mounted` for the saved inputs.
