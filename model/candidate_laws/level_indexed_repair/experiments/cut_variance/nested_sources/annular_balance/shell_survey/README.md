# Can the two shells supply the gravity reading?

A physical survey can test one combination of motion and light using only the two shells between three spherical boundaries. The unknown change in volume inside the smallest boundary cancels. A census of freely travelling payments gives a measurable candidate for the two shell volumes. On opening 1500 this census fails the required sign test for every choice of four independent positive calibration factors.

## What the geometric survey needs

The same identity fixes the mean response of [each shell separately](WINDOWS.md). The prepared boundary and interior entropy readings predict opposite outer-shell changes on the same background.

A central observer can convert an optical transverse length to a physical one with the shell clock’s proper rate. The optical measurement uses the [changing bearings of a free body](radar_tracers/README.md). A [two-speed time-of-flight bound](optical_volume/README.md) combines independently measured optical area with round trips to constrain the volume between markers. [Direct tickets at the shell](../shell_transits/clock_trains/README.md) check the receipt clocks that would supply these times.

Take the weak static spherical comparison and the independently surveyed radii $a<b<c$ on its flat reference. Let $A_R=4\pi R^2$ be the reference area, $\delta A_R$ its measured change and $\delta V_{ab}$ the change of the proper volume **between** the first and second markers. Set $J_{ab}=\delta V_{ab}-b\,\delta A_b/2+a\,\delta A_a/2$ and likewise for $J_{bc}$. The two endpoint terms subtract the first-order volume swept out when a round marker moves. For $Q=2X(g_{\rm lens})-X(g_{\rm motion})$ from the [motion and light comparison](../motion_and_light/README.md),

$$ Q=2c_{\rm light}^2\left[\frac{J_{ab}}{A_b-A_a}-\frac{J_{bc}}{A_c-A_b}\right]. $$

Substitute $B_R=-\delta A_R+2\delta V_R/R$ into $Q=c_{\rm light}^2(B_b-uB_a-vB_c)/(8\pi P)$. The coefficient of the core volume vanishes since $1/b=u/a+v/c$. At fixed measured areal boundaries $J$ reduces to the change in each shell volume. A displacement of a marker in flat space sweeps out $R\delta A_R/2$ to first order and gives zero. The resulting units are squared length times acceleration. [Finite identities](Shells.lean)

The geometry test needs neither a source mass nor a numerical entropy per area. An independent motion survey on these same shells then predicts a held lensing reading. Applying the entropy version still requires the appropriate physical entropy at matched proper volume. The reference shape, source association, motion and optical calibrations and weak-field regime remain premises. Small area gaps amplify survey errors.

## What the observers actually received

Use the 15 homes in the first contact shell and the 20 in the next. At each home launch one unit, wait for clearance and launch a second. Reset before testing the next home. Each receiving observer counts its first payment on each flight and any repeats. The reader matches every paid issue to its receiver along the flight to collection. It sums the readings over all 35 launch homes. Both bounded Level 202 openings, eight backgrounds and two donor settings give 2,240 native flights. [Protocol](PLAN.md) · [Native journals](books.json.gz) · [All readings](readings.json)

The table shows the change on moving the original grant from 0 to 3 on opening 1500. The entropy predictions use the [specified boundary cohorts](../README.md), a known background and source exposure $p=1/4$.

| Additional funded homes | Required entropy contrast | First receipts, inner / outer | Repeat receipts, inner / outer |
|---|---:|---:|---:|
| 9 and 6 | $-v\ln3$ | −15 / −15 | −16 / −24 |
| 9, 4 and 6 | $+\ln3$ | −11 / −9 | −11 / −12 |

The displayed counts are for the second launch. On the first launch both types of reading have zero total change in each shell on these backgrounds. The detector does register changed routes. For example, on the background with no additional grants, launching twice at 34 makes observer 48 receive a payment at credit 1806 on the second flight when the original donor was 0. The other bank gives 48 no receipt on that flight.

**Can calibration recover both signs?** Assign nonnegative volume weights $x,y$ to first and repeat receipts in the inner shell, and $z,w$ to first and repeat receipts in the outer shell. Absorb each positive area-gap denominator and any common conversion into the four weights. Treat the contact cuts as fixed areal markers for this proposed instrument. Its two signed readings are

$$F_5=-15x-16y+15z+24w,\qquad F_7=-11x-11y+9z+12w.$$

The counts force $5F_7-3F_5=-10x-7y-12w\le0$. A negative first reading forces a negative second reading. The physical interpretation of this entropy asks for a negative first and a positive second. At least one aggregate mismatch in entropy-contrast units therefore has magnitude at least $(5+3v)\ln(3)/8$, greater than $5\ln(3)/8$. Independently weighting the first launch adds zero here. This excludes the stated four-gain calibration. Observer-specific sampling efficiency, source-dependent visibility and measured boundary motion need their own tests. [Machine-checked bound](Shells.lean)

A [transverse light survey](radar_area/README.md) bounds a round shell's area with a prompt return and two angles. On opening 1525, [288 tagged radial returns](../regional_algebra/stock/parity/ranging/README.md) reach identified markers; changing the relays’ service pace erases all measured contrasts on 0's receipt clock.

Run `python3 -ISB read.py` to verify the [receipt comparison](read.py) and `python3 -IB acquire.py` with NumPy to repeat the [settlements](acquire.py).
