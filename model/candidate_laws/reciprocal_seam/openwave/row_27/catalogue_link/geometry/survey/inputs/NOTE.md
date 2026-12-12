# Three independent signals and a fourth check

**Two different volume measurements pass the same three calibration signals exactly.** A fourth signal distinguishes them. Their disagreement is carried by a charge record at the receiver. A rank-three response by itself does not identify three spatial directions.

[Measured comparisons](readings.json) · [Calculation](read.py) · [Checks](test_inputs.py) · [Lean identities](Inputs.lean) · [Resolution experiment](../../../../../row_26/catalogue_source/stress/total/retained/volume/NOTE.md) · [Reciprocal clocks](../late/NOTE.md)

This is a simulated follow-up on release **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. Use the matched three placements of the 1572 to 1575 opening. Add 1360240000 to the short addresses. The two readers and all three voltages were known. Use separate calibration copies of each active arm, holding the field during bookings and counting one c2 advance per paired record by c3. Compare pilot-on and pilot-off with the same ordinary preparation. Normalize by the actual signed write. Reading these gains requires no fit to the work or the area.

## A calibrated three-dimensional response

Take one turn at the [separate sender](../../../../../row_26/catalogue_source/stress/capacity/NOTE.md) on 77341 and compare the first and second arrivals on separate runs. Then exchange the stocks on tap 0 from 1234 to 1569 and read after one advance. This is a local probe on a separate pair with no receiver endpoint. The signed writes on the three preparations are $+1,-1,+1$. End each test after the reading. No claim of passive travel is made for a booked exchange.

Both readers of the volume experiment give the same changes per signed input. In their three coordinates the columns are
$$
D=\begin{pmatrix}
0 &-1/1539&-1/9\\
1/171&859/87723&-1/171\\
-1/171&-916/87723&1/171
\end{pmatrix},\qquad \det D=1/2368521.
$$
The first two columns use different waits for the same transmitter. This proves rank three in signal space. It gives no angular or proper-length calibration. Using launch units divides each covariance volume by the same $|\det D|$, leaving its log derivative unchanged.

Why is the local input needed? For a pure electric impulse write $q=e_4-e_{10}-e_{23}$ and $v$ for the difference of face columns 77348 and 77458. On every exterior completion $Kq=v$ and $Kv=6v$ for the weighted face update. All contacts away from the three hexagons have zero projection on both. The electric response at the next advance is $(I-K/9)$ times the initial impulse. Thereafter the recurrence has coefficient $2I-K/9$. Both projections therefore stay zero by [induction](Inputs.lean). The identically repeated face rows give equal changes on taps 7,10,11 and on 22,23. All such remote impulses at any waits and their linear combinations obey $X_1-X_2-X_3=0$. The first two columns already exhaust that plane. The local stock exchange gives $-1/9$ in the missing direction.

## The comparison that distinguishes the readers

The adjacent taps 22 and 23 are 1241→1243 and 1243→1240. Keep $B=E_{23}-E_{22}$. Their face rows coincide. The common blank, ordinary pulse and reference tours cancel in this difference. The three preparations give $B=0,0,1$, respectively. It is an observable integer difference even without knowing the placement. Its value is fixed under free evolution. On these records the two coordinate lists are related by
$$
 X_{\rm alt}=X-\ell B,\qquad \ell=(1,0,-1/2)^\top.
$$
The summed voltage $Z$ agrees because $(1,3,2)\ell=0$. For the zero-work control the mean placement contrast of $X$ is $\ell$, whereas that of the alternate reader vanishes. The same adjustment cannot hold the two resolution volumes fixed.

On a fresh middle-arm copy perform an exchange at **tap 22**. It writes $-1$ on the enrolled contact. After one advance, per unit signed write, the first reader returns $(-1/9,1/171,131/342)$ and the second returns this vector plus $\ell$. Their difference persists at every wait. The low and high preparations have zero write at 22 and give no calibration there. The fourth input changes the charge inside the detector and is deliberately local. It distinguishes coincident signal responses without purporting to be a fourth ray.

If both readers retain $B$, the change of coordinates is invertible and has unit determinant. The four-column response with the tag included has determinant $-1/2368521$ for either reader. Even just centring each triple separately at fixed $B$ gives identical residuals on every copy. The freedom seen when trimming the record to three numbers therefore has a directly measurable origin. A proof using one particular trim still needs to explain how the spatial survey selects it.

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.survey.inputs
d=$(printf %s "$m" | tr . /)
python3 -B -m "$m.read" | diff - "$d/readings.json"
python3 -B -m pytest -q -o consider_namespace_packages=true -p no:cacheprovider "$d"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$d/Inputs.lean")
~~~
