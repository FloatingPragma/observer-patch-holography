# Can one supplier weigh either charge separately?

The same two-contact reference supports independent negative and positive switches. A finite supplier pays for the transferred charge. With two different suppliers feeding 6857, the negative switch changes the sharp chart meter by **$-71/816$** after subtracting the recorded radiation and supplier energy. Moving the first supplier to 6859 changes that reading to **$+5/68$**. Activating both switches restores the supplier and gives the same chart change **$-15/34$** at either attachment.

These are energy changes between sharp preparations. A negative change means that the final preparation reads lower than the chosen reference. The [stationary comparison](TRANSFER.md) uses a different reference line. [Calculated readings](reservoir.json) · [Charged transport](reservoir.py) · [Independent field and occupancy checks](test_reservoir.py)

## Charges and bookings

Use the [compensated chart](CONJUGATE.md) of `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The short addresses have prefix **155780**. The rank-49 camera contact is 6150 with 6151. The [wiring](../../row_30/collective-wiring.json) and [reciprocal enrollments](../charged_recoil_grating/closed-enrollment.json) supply the links. The readings are predictions on commissioned replicas with a chosen field aperture, apparatus and preparation.

Contact $W$ at 6150 and 6151 and contact $V$ at 6169 and 6171 each hold two weak singles. Each stationary colour label supplies one positive third of $e$. Keep the six chart colours and add three on a branch with two more weak singles. In each preparation the observers count three lower singles of charge $-e$ and nine colour thirds in total. The switch labels refer to deviations from the same reference.

| Settings | $W$ | $V$ | Supplier in order of distance | Charge supplied to chart |
| --- | --- | --- | --- | ---: |
| Neither | $U,L$ | $L,U$ | $L,U$ | 0 |
| Negative | $L,L$ | $L,U$ | $U,U$ | $-e$ |
| Positive | $U,L$ | $U,U$ | $L,L$ | $+e$ |
| Both | $L,L$ | $U,U$ | $L,U$ | 0 |

An extension is necessary within this class of stock preparations. The negative setting puts three lowers on the contacts. Absolute balance requires at least nine colour sites. At fixed inventory the positive setting needs at least two lower-bearing sites outside the four contact addresses. Together that requires at least 15 sites. The chosen 19-site device keeps the original 14-site chart intact.

Enable five bridge links in addition to the sixteen chart links. For the outer supplier the branch runs 6857, 6862, 6863, 6861, 6853, 6898. Place its two weak singles at distances 1 and 5 from 6857. The inner supplier uses distances 2 and 4 on the same links. The moved supplier repeats the outer arrangement on 6859, 6858, 6905, 6910, 6898, 6853. The other three branch sites hold colours 1, 2 and 3 in increasing distance order. The three active field faces and both material meters are unchanged. Extra material contacts are parked outside the bookings.

## Prepare and read all four arms

Start each arm on the reference with the curl-free electric mean, zero mean magnetic field and the common c5 covariance. Exchange the end stocks along a path by applying all swaps in order and then reversing all except the last. This restores every intermediate stock. The negative setting exchanges 6150 with the near supplier stock through 6857, continuing through 6859 if needed. The positive setting exchanges 6169 with the far supplier stock through 6886, 6887, 6884, 6904, 6856, 6859 and, for the first two suppliers, 6857. Finish with a swap of the two supplier stocks controlled solely by the negative setting. It restores the supplier when both switches act and exchanges equal labels for the negative setting alone.

Prebook the three blocks in this order on matched comparison clocks. A disabled block withholds the same bookings. Each participating owner commits a record per comparison with one $h=1/3$ field step after the booked exchange or hold. The clocks count 33 comparisons with the outer and moved suppliers and 29 with the inner one. The final block requires no prompt report from the opposite contact. The two sign settings can be chosen independently before launch. The sharp swaps have amplitude one. Each current enters with opposite signs at the two ends of the booked link.

The recorded stock words alone do not account for the field work. On matched replicas read all terminal seam means and repeat after one free step. With $C$ the face boundary, solving $E'-E=h C B'$ gives the three outgoing magnetic means. The chart energy above the common covariance is $(\|E'\|^2+\|B'\|^2-h B'^\mathsf T C^\mathsf T E')/36$ in the [c4 convention](../../../SPEC.md#declared-construction). Owners 6886 and 6887 compare opposite readings at the terminal count and six subsequent counts on matched copies. The [local receiver](../../row_08/RADIATIVE_READOUT.md) independently resolves the radiation. For the outer supplier its values are 0, 0.08404442, 0.99100584 and 1.16476331 in table order. Subtract this separately for each arm. The remainder equals the curl-free reading for the terminal charge at every setting.

Read each bridge at both ends. Its signed flux in thirds is fixed by the total charge beyond it. Their summed squared readings divided by 36 give the supplier cost. For the outer and moved suppliers it is $14/36$ in the reference and $23/36$ for either single switch. For the inner supplier it is $7/36$, $19/36$ and $31/36$ for the reference, negative and positive settings respectively. Exchanging the reference's two supplier stocks leaves its cost unchanged in all three arrangements. Write the supplier increment as $\mu n + K n^2$, where $n$ counts the change in lower occupation of the supplier. The two measured costs give $\mu=0,\ K=1/4$ for the outer and moved suppliers, and $\mu=1/6,\ K=1/2$ for the inner one. This is a finite addition and removal comparison.

## Subtract the supplier and measure the interaction

The material meter adds the two contact means. They total 1, $1/2$, $1/2$ and 0 in table order. Combine them with electric excesses at the declared unit gain. Define $I=\Delta_{\rm both}-\Delta_- -\Delta_+$ with all changes measured from the reference.

| Supplier | Negative with supplier | Positive with supplier | Negative on chart | Positive on chart | $I$ on chart |
| --- | ---: | ---: | ---: | ---: | ---: |
| Outer | $133/816$ | $5/48$ | $-71/816$ | $-7/48$ | $-5/24$ |
| Inner | $67/272$ | $25/48$ | $-71/816$ | $-7/48$ | $-5/24$ |
| Moved | $11/34$ | $-1/51$ | $5/68$ | $-55/204$ | $-25/102$ |

The supplier column includes the five bridges after removing radiation. A direct check solves Gauss's equation on all 19 sites. If $a,b$ are the two changes of the static chart flux, their sum gives the combined change and $I=a^\mathsf T b/18$. A second implementation propagates the signed current histories as coherent kicks in the three radiative modes. Halving both charged exchange gains keeps every full swap and field reading, and changes the combined sharp chart reading to $+1/17$ above reference. It leaves $I$ fixed.

Calibrating the supplier accounts for the change between inner and outer placements. It does not erase the electric work of changing the attachment. The single-switch readings retain that dependence even when the supplier's linear cost is zero. The measurements therefore identify transfer costs for a named apparatus. Assigning half the combined reading to an isolated negative charge would require an additional physical premise.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -m "$pkg.reservoir" --verify
python -B -m unittest "$pkg.test_reservoir"
~~~
