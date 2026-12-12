# What if the two observers choose their times independently?

**With the four-lap mixture, the marked sender adds work, the probe moves inward and a nearer hand slows more. The beam turns inward. Whether it arrives later depends on the clock.** A timing control tests the same apparatus with no dependence on the distance to the probe.

[Calculation](independent.py) · [Readings](independent.json) · [Gate choices](NOTE.md) · [Limits of the age sum](../ASYMPTOTICS.md) · [Scalar transfer test](TRANSFER.md)

On the c5 blank, A at the centre makes one red or blue encounter at a uniformly chosen paired count from $-L$ to 352. The negative counts are relative to the flash launch. Draw B's one encounter independently from counts 0 through 352 and all faces with $|j|\le40$ and $|2i+j-40|<120$. This wider slab contains every tested packet. A and B also draw the pulse choice and link independently, with the same distribution. Use separate parked hands, swapping in A's colour only for its contact. Pause translation until the probe release. Compare the same operations on copies with the sender colour changed. Both orders enter. No field or optical reading selects a time.

The red-minus-blue change of A's channel is independent of its incident angle. It changes no mean current directly. Even a preceding B cannot detect the later colour choice in the first moment of the outgoing beam. For a shared count take A before B. The commutator is zero at this lag. Consequently the response at B's count $n$ sums just the [two-contact differences](../NOTE.md) at positive lags through $L+n$. The longest history plus every queried coordinate is below 1024. There is no periodic image. The 448-crop standing preparation would be insufficient here.

For the flash use the plane launch at range 40 and the width-48 filter. Apply the transposed propagation and aperture weights to the cumulative currents. Call the paired centroid change $t$. Let $s_i$ be the change in fractional loss of B's local hand at count $i$, measured on stopped copies. For blank normalized filtered intensity $y_n$ the endpoint change is
$$
 t_B=t-\sum_n y_n\sum_{i=0}^{n-1}s_i.
$$
This compares independent calibrated averages. It keeps the time dependence of the hand throughout the trip. The marker is read after the first free interval at launch. Only B's count zero can change that release.

The table gives coefficients per unit product of the two slot probabilities. Divide by $(353+L)\times3\,416\,687$ for one draw at each end. The added work in the gate comparison is per sender draw. Keep these conventions separate when comparing strengths.

| Pulse draw | Lead $L$ | Paired delay | Hand loss during flight | Endpoint delay | Turn in radians |
|---|---:|---:|---:|---:|---:|
| +1 or −4 | 0 | −0.40620 | 0.01867 | −0.42487 | −0.03565 |
| +1 or −4 | 160 | 0.04823 | 0.26308 | −0.21484 | −0.06213 |
| +1 or −4 | 352 | 0.66114 | 1.05253 | −0.39139 | −0.06969 |
| +1 or −3 | 352 | 0.00798 | 0.60709 | −0.59911 | −0.01352 |
| Equal work control for +1 or −3 | 352 | −0.60293 | 0.60725 | −1.21017 | +0.06028 |

At lead 352 the four-lap mixture gives a loss of 0.01194 at radius 20 against 0.00319 at 40 at launch. All nine releases are inward. Yet $-R^2\delta x$ ranges from 0.01750 to 0.04925 at the same exposure. The test independently recovers the earlier 352-lag marker means by dividing by $352\times121$. At zero lead every initial displacement vanishes. These comparisons establish a response to a pair of controlled operations. They leave its interpretation as a stationary mass source or a common proper clock open.

Run from RER with the Collider checkout alongside it.

~~~sh
export PYTHONPATH="$PWD/../large-defect-collider:$PWD"
p=model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation.optical_mass.gateway.active.mixed
python3 -B -W error -m "$p.independent" --verify
~~~
