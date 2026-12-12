# A shared clock without a shared zero

**Near and Far recover the same order and rate from their own electric readings.** They can match 2,893 distinct sightings in the archived record. Hide the beginnings of their histories, give each receiver its own origin and let them exchange only signs. Two matches give $F=N-252$ on the cropped histories. All 2,199 remaining matches agree. A calibration with a different label scale returns $5/7$.

There is an important check on the apparent one-step delay between these receivers. **One owner can read both signals locally.** After the same marked electric opening, one contact changes at comparison 2 and another at 3. The one-step separation alone cannot measure travel between the owners. This is a clock made of field comparisons on a fixed aperture. A change in the rate of independent proper clocks and a change of light bearing due to the same material source remain open.

[Receipt](measurements.json) · [Signal and alignment](clock.py) · [Archive and detector replay](measure.py) · [Finite clock theorem](Clock.lean)

## The same signal in two local records

Use the two deposited histories on Level 202 at radius 3,000, shot 0. Near records contact 51 from 1597173408 to 1597173411. Far records contact 1 from 1597173328 to 1597173456. Both partners verify opposite outward readings at every sample. Let $n,f$ be the successive increments in thirds of $e$. Constant reading offsets cancel. The [27-face calibration](../../../particles/observer_census/free_modes/rest_term/README.md) gives the operator $G=C^TC$ for the oriented incidence $C$.

For the centered second difference $Dx_j=2x_j-x_{j-1}-x_{j+1}$ put $U=9D-6I$. After opening, the free step gives $9Dq=Gq$ for the magnetic record divided by three, with unscaled increments $Cq$. Define one local signal at each end.

$$
s_N=(U^3-2U)n,\qquad s_F=(I+2U-4U^2+U^4)f.
$$

The first uses seven increments and the second nine. The receiver can label the middle comparison after collecting the window. Directly multiply the two detector rows of $C$ by these polynomials in $G-6I$. The resulting rows agree exactly. The ten rows formed by the powers zero through four have rank nine. The displayed identity therefore spans every relation in that class, and degree three on both sides is insufficient. This identity uses no opening phase, absolute time or chosen source amplitude. It holds for any free history on the calibrated aperture with the same frame.

The replay tests all 2,992 complete centers of the deposited traces. No signs or magnitudes differ. The minimum absolute signal exceeds 0.0002. The absolute tap sums are 26,940 and 806,461. Even an error of $2\times10^{-10}$ per raw increment leaves every sign unchanged. This is a sufficient numerical accuracy bound for these records.

## Inferring a rate

Each observer forms consecutive strings of 100 signs. Every such string occurs just once in the full record. At length 99 there is a repeat. The comparator receives only the strings and their local labels. Near uses the signal from index 137 through 2688 and Far from 389 to the end, starting new counts at zero. The first matched pairs are $(252,0)$ and $(253,1)$. The later checks overlap one another. They are consistency tests of these histories.

For any two sightings, a clock label $a(u+d)+b$ can depend on a scale $a$, a constant delay $d$ and a local origin $b$. Here $u$ indexes the agreed sightings. [Lean](Clock.lean) proves that the ratio of label differences determines the relative scale uniquely. A fixed one-way delay and an origin shift are indistinguishable. A delay growing linearly with the sighting label can also mimic a rate change. The theorem requires a fixed delay or a separate delay measurement. In a calibration control the clocks label their sightings by $7N+3$ and $5F-100$. The comparator returns $5/7$. A one-count jump partway through Far’s history spoils 1,201 predictions.

A second rate check uses [the shared lines](../../../particles/observer_census/free_modes/README.md). Take separate 200-increment windows beginning at zero-based offsets 137 and 389. A nonzero 50 by 50 Hankel determinant modulo 1,000,000,007 and the matching order-50 recurrence certify all 25 conjugate pairs in each. The frequencies agree without aligning origins. If both observers sample the same stationary lines uniformly below aliasing, their angular frequencies per sample scale with the sampling interval. Ordering the frequencies fixes the pairing. The interval ratio is one. Keeping every other Far increment doubles every angle. The eigenvalue row-sum bound below 18 puts the original angles below $\pi/2$, so none wraps. Both comparisons measure a rate in this field record. The schedule supplies its relation to other clocks.

## Two contacts on one observer

Denote the oriented increments by $n,f$ as before. Rows of the measured incidence give the following outward triplets.

| Observer | Ordered contact numbers | Outward increments |
|---|---|---|
|1597173408|51, 52, 53|$n,-n-f,f$|
|1597173456|1, 52, 105|$-f,n+f,-n$|

The two observers share contact 52. Each can follow the other channel without moving. At the first joint nonzero reading the first observer's triplet is $(-23,22,1)/243$. This is a new reading on the Collider replay. Only contacts 51 and 1 have deposited histories here.

Alternating the two channels produces an apparent frequency change. Algebraically this gives $(n+f)/2+(-1)^j(n-f)/2$ for zero-based $j$. The scaled recurrence polynomial $P(z)$ gains a reflected copy $P(-z)$. The observed order is exactly 100 and all 250 fixed-channel predictions tested on the switched series fail. A stationary owner alternating two slots produces exactly the same observations as a relay alternating sites with the indicated signs. Tracking the original channel on both owners restores it. These data distinguish a changed readout frame but cannot identify motion from that change.

## Source check and replay

Use the [seam 71 comparison](../../../particles/observer_census/free_modes/photon/README.md) at formation 30004791520251, owners 1597173417 and 1597173422. On 128 steps of the Collider replay, subtracting shot 43 from 0 gives the same response as subtracting 17 from 40 on all 193 contacts. The first changes at the two taps occur at 2 and 3 for shots 0 and 40. With that transfer removed, shot 43 gives 4 and 5. The blank 17 is silent. The common signal agrees at all 120 eligible centers of each shot. This comparison changes the emission itself. It supplies no independently varied gravitational source acting on a fixed probe.

From RER with the [observations mounted](../../../RUNS.md#local-data-and-collider) and the adjacent Collider checkout, run

```sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_clocks.measure --verify
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_27/catalogue_clocks/test_clocks.py
```

Use `--archive` for a different observations directory and `--collider` for the Collider root. The receipt verifies release `20261203-electric-seams-v1`, run manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`, both archived file hashes and the Collider kernel. In RER’s Lean directory run `lake env lean -DwarningAsError=true <absolute-path-to-Clock.lean>`.
