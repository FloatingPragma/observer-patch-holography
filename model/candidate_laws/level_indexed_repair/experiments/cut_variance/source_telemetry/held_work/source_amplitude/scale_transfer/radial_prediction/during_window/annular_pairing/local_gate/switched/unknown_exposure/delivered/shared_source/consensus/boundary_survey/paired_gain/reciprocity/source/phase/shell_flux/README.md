# Which radial source differences do the observers resolve?

On all 22 complete clearings of bounded Level 202 opening 1500, the observers recover the work admitted in **each of nine contact shells about observer 0**. They can do this while homes 4 and 43 withhold their journals, with no assumption about which interior homes supplied the work. This retrospective check uses the [archived source assays](../README.md).

| Admission | Outward / inward payments across cut 5 | Radial admission inferred |
|---|---|---|
| None | 0 / 0 | Zero at every shell |
| One at home 4 | 1 / 1 | One on shell 6 |
| One at home 43 | 6 / 6 | One on shell 7 |
| Three at home 4 | 5 / 5 | Three on shell 6 |
| One at each of its three neighbours | 5 / 4 | One on shell 5, two on shell 7 |
| One at home 0 | 2 / 1 | One on shell 0 |

These counts hold on both annular placements, 10 and 11. In the two three-unit preparations the earlier meter gives identical forty rim counts and identical compressed interior reports. Observer 1 receives payload 31 from home 4 on its own first, third and ninth new entries in the central preparation, and on its first and third in the spread preparation. The pooled boundary records determine the total admitted inside the cut even when individual crossings recur. On each 96-launch control the nine-shell reader gives 48 on shell 6 and 48 on shell 7.

**Why the subtraction works.** Each home knows which door and neighbour a journal entry names. On any contact cut, count every outward payment once and subtract every inward payment to get $Q_k$. When both neighbours report, the reader matches each directed series by occurrence order and payload. At a silent home the other endpoint supplies the crossing. Every boundary edge on these nine cuts has at least one reporting endpoint. The comparison uses the observers’ completed books and needs no synchronized clocks. In a clearing without interior absorption, conservation gives $Q_k$ equal to the admissions inside cut $k$ when beginning and ending mobile stocks agree there. Thus the admissions on shell $k$ are $Q_k-Q_{k-1}$, with $Q_{-1}=0$. Changes in retained stock would have to be added. The result distinguishes radial bins of funded work and leaves locations within each bin unresolved. [Reader](read.py) · [All crossing totals and controls](readings.json)

## One aperture for both motion and lensing

The three-unit alternatives give a conditional prediction for two instruments on the **same** source. Establish independent physical radii with $R_1<b<R_4<\min(R_{13},R_{15})$, where the subscripts name homes. Assume cold, positive ordinary masses and the ordinary weak-field, thin-lens response with negligible gravitational slip. Compare uniform spherical shells, or the orientation-averaged linear response of the localized deposits at those radii. An individual image of discrete homes can give a different shear. Use the sphere-averaged inward acceleration at $b$ and tangential shear in calibrated excess-surface-density units at projected radius $b$. All foreground contributions outside these named changes and any other responding stresses must be matched between preparations. [Shell projection and angular averaging](../../../../../../../../../../../../../../../../../../../profile_reading/README.md) · [Observed shear and surface-density calibration](https://iopscience.iop.org/article/10.3847/2041-8213/ad58b0)

Write $C$ for the mass at 4 in the central preparation, and $i,o_1,o_2>0$ for the inner mass and the two outer masses in the spread preparation. For each outer shell put $L_j=L(b/R_j)$, where $L(x)=(1-\sqrt{1-x^2})^2/(2\sqrt{1-x^2})$. This is strictly increasing in $x$, so $L_4>L_{13},L_{15}>0$. For spread minus central the shell theorem gives $\Delta g=Gi/b^2$. The optical projection gives

$$
\pi b^2\,\Delta(\Delta\Sigma)=i+C L_4-o_1L_{13}-o_2L_{15}.
$$

If an independent calibration establishes $C\ge o_1+o_2$, the optical right side exceeds $i$. Conservation of total ordinary mass, $C=i+o_1+o_2$, suffices even when the individual units have unequal masses. The two instruments therefore predict $\pi G\,\Delta(\Delta\Sigma)>\Delta g>0$. The inequality requires neither a fitted radial profile nor a numerical value of any shell radius. It still requires their physical ordering, a calibrated aperture shared by the two readings and the stated mass comparison. The recorded nine-shell work profile alone supplies none of those calibrations. An OW-19 result must establish the positive excess source in gravitating units at the ordinary coupling and predict held motion and lensing.

**Measurement precision.** Write the two readings in units of mass, $Y=\pi b^2\,\Delta(\Delta\Sigma)$ and $D=b^2\,\Delta g/G$. Let $e_M$ bound the possible mismatch in the total ordinary masses, $|C-(i+o_1+o_2)|$, and let $e_Y,e_D$ bound the errors of the two readings in those same units. With $L$ evaluated at independently calibrated radii, the measured difference $Y-D$ has the lower bound

$$
(i-e_M)L_4+o_1(L_4-L_{13})+o_2(L_4-L_{15})-e_Y-e_D.
$$

A positive bound certifies the sign. Evaluate it over the full radius and mass calibration intervals when those inputs are uncertain. The error margin is a property of the conditional comparison. The slice records give no measured value for $Y$ or $D$ yet. [Lean proof and exact sign condition](MotionAndLight.lean)

Run `python3 -ISB read.py` from this directory. It reads the existing native journals and the published contact map. Donor labels enter only after the estimate to score it.

[Stopping the unit before clearance](retained/README.md) repeats the measurement on eight unfinished transfers. Adding the observed change in available payments recovers each shell admission on this preparation.
