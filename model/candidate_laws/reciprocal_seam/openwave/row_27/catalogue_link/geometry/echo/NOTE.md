# Two contacts recover the incident pulse

**At either material site the opening signal and the pilot can be separated before the first exposure.** Two contacts suffice to predict all three incident means. One extra reading separates two pilots that these contacts cannot distinguish. No model of the material response or angular convention enters.

[Replay](read.py) · [Collider check](flight.mjs) · [Readings](readings.json) · [Independent matrix checks](test_decode.py) · [Lean inversion](Decode.lean) · [Two charged launches](../../../../row_28/record_ball/capacitor/echo/direction/README.md) · [Four paths](../NOTE.md) · [Marker](../../material/launch/NOTE.md)

## What to compare

Use 77348–77458 on release **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. The two receipts have identical contacts, faces, orientations and corner counts. Their preparations differ. Only the linear transfer coefficients carry over from the charged plates. This exploratory calculation uses simulated follow-ups on the [balanced opening](../../opening/NOTE.md).

Add 1360240000 to the addresses below. Keep the existing two-gap hand calibration and supply one free advance per paired count. Use separate copies for each contact and compare opposite ends. Subtract the same stationary preparation with both signals parked. Leave the relay off.

* At zero open 1572 → 1575 on tap 6. In thirds of charge its write $w$ is zero or $+3$ with equal weight. Use $3/2$ for the average over both outcomes. Parked copies give zero.
* After one advance launch $m$ signed trips of P on 77461 with 1577 and $n$ of G on 77347 with 1362. Park the field during these trips.
* At two, before any star interaction, take $a$ from tap 23 (1243 → 1240) and $b$ from tap 37 (1547 → 1544). Tap 23 is opposite the relay convention. Owner 1547 is a leaf of the first star. These calibration copies are separate from flight copies.

## What follows

With $C$ the oriented contact by face matrix and $A$ the diagonal of corner counts divided by six, put $J=CA^{-1}C^\top/9$. The opening contributes $(I-3J+J^2)w e_6$ at two, and the pilot contributes $3(I-J)(m C_P+n C_G)$. The relevant output contacts all have both faces listed. The opening's first affected faces have all their neighbours listed too. P borders one unlisted face, which cannot enter any queried pilot tap after a single advance. The [matrix test](test_decode.py) verifies the columns and two extensions of the missing incidence.

Writing $x=(3m+4n)/57$, the two records are $a=x-127w/513$ and $b=x-w/1539$. Both stars, centred at 1546 and 1223 on separate preparations, receive **$(b,-b,0)$** in the marker's $X,Y,Z$ order. Thus

$$
 w=81(b-a)/20,\qquad x=(381b-a)/380,\qquad
 \Delta E_{23}(1)=9(a-b)/20 .
$$

The last prediction can be checked on earlier copies. The charged launches give gains $(4/9)/(-4)=-1/9$ from 6 to 23 and $(-1/57)/(-3)=1/171$ from 7 to 37. Their product equals the two-step coefficient from 6 to 37. The second step uses no relay. The opening alone gives **$-1/513$ on transfer and $-1/1026$ on average** at 37. Delaying the transfer by one count makes the prediction for the earlier reading $-3/20$ while its actual change is zero. Halving the field step also breaks this calibration.

For $4P-3G$ the pilot disappears from both readings exactly as it does at the stars. The matched $4P+3G$ gives $x=8/19$. Slot zero at listener A, 1596 → 1590, reads $c=-m/6$ and separates the cancelling pilot from silence. Then $n=(57x+18c)/4$. This predicts all remaining entries at A and B (1629). Their triples are $(c,-c-b,b)$ and $(-b,c+b,-c)$. With absolute error at most $1/38$ on each difference the inferred integer trip counts round correctly. No such precision is claimed for sampled data.

These electric means determine the incident shifts for the specified appointments. Use the two opening branches separately before averaging any nonlinear stock response. Neither the pilot projection nor the extra contact identifies a polar angle, a retraced light ray or a proper duration.

From RER, omit the full flag for offline replay.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.echo
p=$(printf %s "$m" | tr . /)
PYTHONPATH="../large-defect-collider:$PWD" python3 -B -W error -m "$m.read" --verify --full
python3 -B -W error -m pytest -q -o consider_namespace_packages=true "$p"
(cd Lean && lake env lean "../$p/Decode.lean")
~~~
