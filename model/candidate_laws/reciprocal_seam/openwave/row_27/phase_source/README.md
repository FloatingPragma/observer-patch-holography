# When does the energy of a neutral source change the light record?

**The six energy readings at owner 0 predict the scattered light at two distant stations.** The same total energy can give different light records. A four-record shift of the launch almost halves the response in one direction. The whole measured change cannot be a stationary travel delay.

[Unknown source age](AGE.md) · [Plan](DESIGN.md) · [Replay](measure.py) · [All four readings per setting](readings.json) · [Independent calculations](test_scatter.py) · [Finite identities](Transfer.lean)

## One measured source, two kinds of receiver

Use the [neutral four-stock preparation](../../row_26/vacuum_release/composite/README.md) of the [two-body release](../../row_26/vacuum_release/composite/field_release/README.md). At owner 0 place a lower and at 3, 256 and 1024 three different colours. The six exits in the receipt are ordered by owner and then destination. The two real preparations have exit amplitudes $\pm\eta$ relative to the central word, $\eta=1/33$, squared normalization $Z=1+6\eta^2$. Reverse all signs to raise the measured work by $132/365$ at preparation. Both retain the same electric statistics. Coherent preparation, the exchange appointment and c2 through c6 are supplied. These are whole-sphere Level 4 predictions at full enrollment, seed 2026120113, release 20261203-electric-seams-v1, manifest SHA-256 dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a.

* On dark copies let the field evolve to comparison 12. For each exit read the odd dressed exchange probability on separate copies. Higher minus lower gives $D_e$. The sum is **0.3591741071** at that comparison. All other terms of the material energy have the same expectation in both preparations.
* On pilot copies send the central colour through exit $e$ into the vacancy by a full swap with its native electric write $k_e$. Owners 57 and 773 read magnetic changes $G_{9e}(n)$ and $G_{429,e}(n)$ on their unit-area faces, against no swap. No light runs during the source calibration.
* On test copies send a signed unit electric loop around one face, with no field step during the tour. A lower at 59 with colours at 56, 57 and 58 supplies the face 9 sender. For 429 use a lower at 775 and colours at 772, 773 and 774. Each star has a compact gradient field zero on the source exits. Fill the other tour sites with neutral upper singles. The touring colour returns and the opposite tour undoes the electric write. Matter is parked except for this tour and one isolated source exchange.
* At comparison 12 give one uniformly chosen exit a balanced exchange $(I+iS_e)/\sqrt2$. Use all final words. The receiver reads its magnetic mean minus the mean without that exchange. Repeat with both tour signs in each source preparation. The contrast $Y$ is half the signed tour difference for the higher preparation minus the corresponding half-difference for the lower. This is a mean over six possible appointments. The all-contact material release has a different generator.

The receiver counts 24 records from the commissioned launch slot for each trial, using agreed c3 and c6 comparison counts. Vary the launch slot while keeping the source schedule fixed. No conversion to a universal time is made.

| Launch slot | $10^6Y$ from 9 to 429 | $10^6Y$ from 429 to 9 | $10^6Y$ from 9 to 429 at equal work |
|---|---:|---:|---:|
| 0 | 3.247910 | 3.247909 | −3.379482 |
| 4 | 1.740454 | 1.721169 | −2.614708 |
| 8 | 1.438245 | −0.045890 | 0.277446 |
| 12 | 0 | 0 | 0 |

The equal-work column reverses $(+,-,+,-,+,-)$ against itself. The whole chart has a reflection permuting the six exits as $(12)(36)(45)$ in one-based order and preserving the source. It exchanges the two preparations up to colour relabeling. It fixes face 9 and sends 429 to 293. The dark readings pair exactly by this symmetry. The optical apparatus at 429 can distinguish the orientations. The receipt also gives all six single sign changes. Copying the initial material word or omitting the exchange gives zero contrast.

## Why the pilot readings suffice

Set $h=1/3$, $\kappa=18$. With incident write $w$ and no initial magnetic change define $U_n w=h\sum_{j<n}E_j(w)$. Summing c2 gives
$$
 B_n=-A^{-1}C^T U_n w,\qquad
 U_0=0,\quad U_1=hI,\quad U_{n+2}=(2I-h^2 C A^{-1}C^T)U_{n+1}-U_n .
$$
Hence $U_n$ is symmetric. In the [two-write phase](../../row_26/vacuum_release/composite/field_release/README.md#the-retarded-comparison) the positive launch $C_i$ changes the late-bra, early-ket exit overlap by the phase
$$
 \alpha_e=-k_e^T U_n C_i/\kappa = A_i G_{ie}(n)/\kappa .
$$
A tour acting after the split contributes the same relative phase for the remaining $n$ comparisons. Conjugating the final exchange displacement by the freely propagated tour cancels any common displacement. At the gate itself the two electric translations commute.

Write $x+iy$ for the dark exchanged-home versus exit overlap including the material amplitudes. The odd probability has the form $d-x$ for a common population term $d$. The extra outgoing population under the balanced pulse is a sign-independent term plus $\operatorname{Im}[(x+iy)e^{i\alpha_e}]$. This follows by squaring the outgoing sum of the undisturbed exit and $i$ times the exchanged home. The half-difference between opposite tours is $x\sin\alpha_e$. The electric change is exactly this population transfer times $k_e$ by the native update. The later free field is linear. Thus for launch at $12-n$ and readout $l$ records after the gate,
$$
 \boxed{Y_{ij}(n,l)=-\tfrac16\sum_e D_e\sin(G_{ie}(n)/18)G_{je}(l)} .
$$
There is no fitted strength. [Lean](Transfer.lean) checks the symmetric recurrence, quadrature subtraction, mirror algebra and time-translation test. The native update, isolated exchange, c4 phase and preparation enter separately. The replay transports both coherent arms and their phases in c5 modes and evolves the resulting current through the Collider. Tests recompute every rounded pilot using integer arithmetic on the dual graph and check the odd and terminal readings with explicit small matrices.

The predicted and replayed contrasts agree within $1.1\times10^{-13}$ using the stored pilot and dark means. These are ensemble calculations at a rounding unit of $10^{-13}$, with no claim that individual shots reach this precision. Rounding the four output means costs at most one such unit. Since $|G|<0.112$ and $|D|<0.06$, rounding both pilot factors and the two odd means costs less than 0.002 further units by $|\sin x-\sin y|\le |x-y|$. The numerical mode calculation itself uses floating point.

## What follows for the row?

For a stationary transfer with fixed endpoints the same impulse and elapsed interval would give the same response. Here the contact null and the earlier nonzero reading violate that equality. The calibrated exchange accounts for the sign-sensitive response in this experiment. This does not bound a common contribution that cancels in the contrast. Nor does it exclude time-dependent geometry. The [two directions](../pentagon_light/free_images/README.md) and [independent clock test](../pentagon_light/proper_frequency/transfer/README.md) still need a common gravitational source for full OW-27.

From RER with the sibling Collider checkout, run

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.measure --verify
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_27/phase_source
~~~
