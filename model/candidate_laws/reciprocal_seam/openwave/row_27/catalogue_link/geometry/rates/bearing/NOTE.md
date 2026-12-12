# Two receivers see opposite changes at the same arrival

At **count three**, compare the signed electric mark with and without stored work. A colour display calibrated from the held counts gives opposite turns at the two stations. The sign comparison survives a common invertible change of detector coordinates. **Removing the measured exchange current removes the entire turn.** This is a directional reading of the contacts. A physical ray bearing still requires an independent correspondence.

[Design](DESIGN.md) · [Replay](read.py) · [Results](readings.json) · [Controls](test_bearing.py) · [Finite identities](Bearing.lean)

## What was recorded?

Use the [three encounters](../contact/NOTE.md) at age zero on 77348–77458, the single signed mark on 77347 and the original stock preparation, without the later clock additions. Release **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. Add 1360240000 to short names. Both [archived port triples](stations.json) read 10, 3, 1 in local slot order. Their [terminal status](../../../../../../coupled/row_schema.json) bytes are 2 and 8. Neither has a held trial here.

Use the [pooled corrected contrasts](../../../../../row_28/record_ball/recovery/ports/cover/README.md) as a common calibration. The registered held experiment alone cannot resolve the marked change. It has no exposure to field work between the transfer and return. In the [traced comparison](../../../../../../coupled/ELECTRIC_READERS.md) different outgoing charges carry orthogonal writes to the link. Changing a sharp initial offset translates all writes together and leaves every pointer probability unchanged. Repeating this comparison alone on different sharp offsets adds no discrimination. The pooled record does not include our incident pilot.

## A local detector for the component that sets the sign

Each station compares opposite launches at its own third c6 count under c3. Write $D$ for the middle slot of the direct signed electric response, half the difference of means. Use a separate [four-setting marker](../../../../../row_28/record_ball/recovery/ports/marker/README.md) on fresh copies. Park the field after arrival. Bring a colour from 1362 to 1374 or from 1360 to 1312 by full exchange on another slot. The pump restored these colours. This leaves the tested field untouched. Use the calibrated colour preparation and phase settings with the neutral upper at 1375 or 1315, respectively. Keep misses. Read the neutral arrival before any internal spread.

From the four probabilities form
$$
 Z=p_2-p_0+i(p_1-p_3)=e^{-i/108}\langle e^{iF/54}\rangle .
$$
Here $F$ is the middle electric reading. In general this measures a characteristic function. Substituting an electric mean into the exponential would be unjustified. For this apparatus,
$$
 Z_+/Z_-=e^{iD/27},\qquad D=27\arg(Z_+/Z_-).
$$

To see why, propagate the launch translation through the three encounters. It commutes with the first exchange. At the second the translated first-interval electric phase at tap 7 is unchanged since the original launch has entry zero there. Equivalently, conjugating that exchange back by one free step dresses its translation by a function of the original tap-7 field alone. The third exchange can respond to the sign. But both middle slots have zero one-step response to a tap-7 write. Their final phase readers pulled back one comparison therefore commute with that exchange. Remove it before comparing the two translated readers. The only remaining factor is the direct displacement. [Lean](Bearing.lean) checks this last operator cancellation given commutation.

For resolution, on c5 the blank variance at either middle contact is below 12 by $K_{jj}\le5/4$ and the [spectral bound](../contact/NOTE.md). The stored oscillation is confined and the static preparation contributes one phase. Without exchanges the magnitude is at least $1-12/5832$. A partial exchange changes the pulled-back phase observable by at most $|T_n(j,7)|/54$ in operator norm, since commuting a full swap through it gives phases $\exp(\pm iT_n(j,7)/54)$ on the two orders. The partial swap has exchange coefficient of magnitude at most one. Remove the three encounters backwards and sum these errors. The [receipt](readings.json) gives the absolute two- and three-step responses and proves visibility above 0.997. A copied intermediate order **in the marker** destroys its interference. Error $10^{-4}$ per marker probability costs at most $54\arcsin(2\sqrt{2}\,10^{-4}/0.997)<0.016$ in $D$. This suffices for the sign. For the two stations on one storage setting, four phases and two launch signs give 16 probability banks. Under independent binary sampling, 404 million repeats per bank suffice for 99% simultaneous coverage by the Hoeffding bound $32\exp(-2N\cdot10^{-8})$. By comparison, a sufficient bound for four third-stock probability banks at $10^{-8}$ per probability and the same coverage is $3.35\times10^{16}$ repeats each. These are conservative sufficient counts, with no claim of minimality. No such banks are in the archive.

The [tests](test_bearing.py) use the registered marker on a mixture of fluxes, then a finite control with two stock orders and noncommuting fluctuations. Altering the last interaction to disturb the observed component spoils the phase ratio.

## Bounding the incident mark

Let $C$ contain the known face columns, $K=C A^{-1}C^T$, and $v=C_8$. The known-column third response is
$$
 (I-6K/9+5K^2/81-K^3/729)v .
$$
Let $J$ be the edges missing their second face. The launch has no support there. Thus the first field is exact and its largest absolute entry on $J$ is $1/9$. At two, the omitted change on each such edge is bounded by $6/(9\cdot9)$ because a face of weight $A_f$ has at most $6A_f$ incidences. All edges of each known column are included. At three the complete receiving slots therefore have error at most $6\sum_{j\in J}|K_{ij}|/729$. This bound allows arbitrary native completions.

## Orienting both marks with the same colour counts

Let $v_k$ be the measured port contrasts on blades 13, −7, 5. Represent local signed electric means $d$ by $\sum d_j v_{k_j}$. This is a weighted comparison of separate records. The three means sum to zero. Put $u=v_{10}-v_1$, $w=v_3-v_1$, and use anchor $r=v_6$. With $a$ the first blank slot the blank and stored readings are
$$
 B=au+Dw,\qquad S=B+\eta u,\qquad
 \frac{\det(B,S,r)}{\det(u,w,r)}=-D\eta.
$$
Here $\eta=\Delta J/171$ lies between $1.855$ and $1.869$ times $10^{-10}$, independently predicted by the signed stock measurements. The normalized determinant is unchanged even by a reflected common frame. The sine in the table uses Euclidean distances of the empirical contrast coordinates only.

| Station | $D$ | Normalized sign | Absolute display sine |
|---|---:|---:|---:|
| 1374 | 0.0499 to 0.1200 | negative | $2.08\times10^{-10}$ to $2.54\times10^{-8}$ |
| 1312 | −0.0840 to −0.0304 | positive | $2.54\times10^{-10}$ to $6.55\times10^{-8}$ |

The pooled determinant is −0.01567. Both panels separately give the same sign. To test conditioning take rows $u/\sqrt2,(2w-u)/\sqrt6,r$. These are orthonormal combinations of the twelve input rows. Leading principal minors put every squared singular value times 8198 between 170 and 600. This also bounds the area and norms used in the sine calculation on the zero-sum plane.

Port 6 was chosen after looking at margins. Apply the [conditional count bound](../../../../../row_28/record_ball/recovery/ports/cover/README.md) to all 36 entries at once. The chance of squared Frobenius error times 8198 reaching 160 is at most $(160/36)^{18}\exp(-62)<5.43\times10^{-16}$. Below this threshold the determinant cannot cross zero. This conditional calculation covers the anchor search within the earlier fixed reader. It gives no resolution guarantee on the tiny electrical contrast, on individual stations or on physical angles. The sign can instead be inferred from the stock reading and the middle marker using the stated finite comparison.

Run from RER with the adjacent Collider. Omit the full switch to use the saved samples.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.rates.bearing
d=$(printf %s "$m" | tr . /)
PYTHONPATH="../large-defect-collider:$PWD" python3 -B -W error -m "$m.read" --verify --full
python3 -B -W error -m pytest -q -o consider_namespace_packages=true -p no:cacheprovider "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Bearing.lean")
~~~
