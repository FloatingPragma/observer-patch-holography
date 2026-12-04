# Does an electric source change a local charged clock?

On the Level 202 enrolled aperture, a lower weak stock and an upper weak stock form a clock. Two neighboring observers compare which port holds the lower stock after a booked exchange dwell. On matched replicas they can let the stock oscillate on the stored source rim or on a second rim. The calibrated exchange frequency is the same at both positions, including when a closed charge tour stores 27 units on the source rim. A changed dwell sensitive to electric storage gives different clock frequencies for the two directions of that tour. Both directions cost the same energy. [Counts and routes](clocks.json) · [Executable](clocks.py)

## Preparations and clocks

The release is `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are fresh simulations on the archived enrollment. The conditional native birth at 1557806150 with donor 1557806151 selects the lower stock at the first port. The other accepted partner label is the upper stock. The selected branch has probability one half. Three distant colour references balance the charge. The timer starts after preparation. Every trial then contributes its readout. [Birth and signed source tours](../../row_29/spatial_carrier.py) · [Field energy and mounted ring checks](../../row_26/neutral_field_source/README.md)

Keep the source faces parked. Run zero or one returning charge tour in either direction on face (3, −1). All material stocks return to their initial ports. One turn adds +3 or −3 on all six oriented seams, with the charge unit equal to one third of the calibrated electric unit. The six baseline seam readings are zero. The electric storage change is therefore $6(3^2/2)=27$ in squared charge-thirds. On each matched replica the same stock travels from its birth port along an enrolled approach that avoids every source and comparison rim edge. The source clock reads the seam from **1557806173 to 1557806175**. The second clock reads from **1557806302 to 1557806303** on face (4, −3). Their approaches preserve the Gauss balance at every port. Only the source clock touches a loaded seam. [Exact preparations and observers](clocks.json)

Write the ordered clock outcomes as $|d,u;F\rangle$ and $|u,d;F+3\rangle$. The outgoing sign at the first end fixes $F$. Exchanging the charged stock increases the flux at that end by three, and exchanging it back restores $F$. On these records the current-carrying full swap $S$ interchanges the two outcomes. During the commissioned dwell the equal single loads give zero contrast energy. The lifted odd-exchange projector $H_0=(I-S)/2$ supplies the continuous hand, with $\exp(-i\pi H_0)=S$. The primary quiet guard on the same pair leaves either ordered record fixed. A full-swap record alone would also admit other continuous interpolations. The particular dwell here uses the specified exchange projector. [Native current and guard](../../../electric.py) · [Exchange projector and contrast](../../../../../experiments/joined_seam/replay.py)

The reference booking calibrates one unit of exchange exposure on each station's two independent port-zero oscillators. Each station compares $2^{20}$ readings per detector setting. Two quadratures per oscillator resolve 21 local appointments on the declared sub-half-turn sampling interval. The local weak-stock order is sampled at 11 of those appointments. Preparation, holding the source, the exchange dwell and endpoint references are commissioned. No booking index supplies elapsed time. [Port-zero clock](../../row_03/local_clock_fringe/observer_readout.py) · [Detector records](clocks.json)

## Two clock laws on the same charged records

The ordinary gap is exactly one for every incoming sharp $F$. A shift of $F$ translates both charged branches together. The matrix of $H_0$ and the local weak-stock reading have the same entries on the translated pair. Thus any initial superposition on these two branches, including one correlated with a spectator reference, has the same weak-stock outcome distribution at every matched dwell. This statement concerns the charged parity clock on a parked link. A detector reading absolute flux can distinguish the source settings.

For a sensitivity test, add $E^2/18$ to each branch during the same dwell. The local gain is one ninth of the electric-storage scale; it is supplied to the changed law. The two stock orders have detuning $D=((F+3)^2-F^2)/18=F/3+1/2$. Both settings preserve charge, the reciprocal sign convention, enrollment and the port alphabet. With the clock initially ordered, its local return probability at elapsed $t$ is

$$
p(t)=1-\frac{\sin^2(\omega t/2)}{\omega^2},
\qquad \omega^2=1+D^2.
$$

For the ordinary hand take $D=0$. Direct exponentiation of the two charged branches and an independent explicit stock-by-flux register give the same records. The changed gap at the comparison clock is $\sqrt{5}/2$. On the source rim it equals $\sqrt{13}/2$ for the positive tour and $\sqrt{5}/2$ for the negative tour. Swapping the two endpoint labels and reversing the seam orientation leaves each prediction unchanged. [Finite-register control](test_clocks.py)

| Source turn | Excess storage | Ordinary source / comparison rate, 99% interval | Electric-phase control, 99% interval |
|---|---:|---:|---:|
| Parked | 0 | 0.9836–1.0161 | 0.9814–1.0196 |
| Positive | 27 | 0.9841–1.0169 | 1.5787–1.6531 |
| Negative | 27 | 0.9845–1.0172 | 0.9811–1.0188 |

Intervals round outward. For a clock with constant offset and contrast, $[1-p(2t)]/[1-p(t)]=2[1+\cos(\omega t)]$ whenever the denominator is positive and $p(0)=1$. Each station infers $t$ from both reference hands. The reduction corrects unequal doubling intervals with $|p'|\le 1/2$, checks the slow hand against the fast hand and keeps every cosine lift within the commissioned frequency band $[0,2]$. Intersecting the five doubling comparisons gives a simultaneous 99% confidence set by a Hoeffding bound over all reference and stock counts in the twelve banks. Changing the timestamp cadence in an independent control changes the frequency inferred from the same material counts. [Reducer and counts](clocks.py) · [Irregular appointments and alias check](test_clocks.py)

## Which frequency traveled?

The stationary charged-clock comparison above uses separate matched replicas. The tagged transfer measurement instead timestamps the same two marks at the emitter 1557806150 and receiver 1557806169 under the neutral star and blank preparations. Their local field event identifiers are (0, 5) and (2, 7). Reducing the retained quadrature counts gives a received/emitted frequency ratio between 0.9550 and 0.9748 for the blank and between 0.9551 and 0.9748 for the star. The stations have different posted cadences. The star/blank double ratio spans **0.97996–1.02062**, with at least 98% joint coverage over the four local oscillator banks. This transfer uses the original star settings and signal. The charged-clock sensitivity experiment uses a separate closed-loop source. [Tagged acquisitions](../../row_26/neutral_field_source/receipt.json) · [Frequency reduction](clocks.py)

The signed clock response in the changed dwell distinguishes equal-energy sources and depends on the charge carried by the clock. It supplies a falsifier for interpreting a local electric shift as a universal response to source energy. Row 27 asks for the observer comparison through a common gravitational metric. That interpretation would require a proper-clock and null-signal identification, plus a source-to-metric implication on the same construction. Neither experiment supplies those identifications. [Row 27 criterion and metric premises](../README.md)

## An independent off-axis redshift test on spherical dust

Two held beacons on the *spherical-dust construction of Interval Echo with published records* measure the frequency of two identifiable light marks in each direction. Their angular separation is 120°. Both occupy areal radius 12 in the equal-radius control. In a separate preparation the first beacon is held at radius 8 and the second at 12. The two emitters use different local origins, proper emission intervals (5/4 and 7/4), and a different photon momentum for each mark. The receiver timestamps each individual crossing of its radius and angular marker. It retains the wave covector there for a second frequency comparison. These records exercise Bernhard's off-axis metric experiment on its own calibrated source. [Off-axis light and echo](../../row_26/four_routes/README.md) · [Spherical-dust clocks and original radial 2-to-4 survey](../../../../interval_echo_published_records/spherical_dust/exterior_reader.py)

| Source | Measured frequency ratio, radius 8 to 12 | Measured frequency ratio, radius 12 to 8 |
|---|---:|---:|
| Blank | 0.999998442–1.000001558 | 0.999998887–1.000001113 |
| Ordinary | 0.996471656–0.996474756 | 1.003538873–1.003541112 |
| Held | **0.993834748–0.993837836** | **1.006200561–1.006202808** |

The separate covector measurements on the held rays give 0.9938361132 outward and 1.0062021159 inward. At equal radius the recorded periods match in both directions for every source. On the held equal-radius path, the same beacons measure a bend of 0.08080650 radians and 0.50946964 units of excess round-trip proper time. Equal clock rates can accompany both optical effects on a calibrated metric. [Recorded marks and bearings](dust-clocks.json) · [Comparison with the proper return](../../row_26/four_routes/dust_light.py)

Both acquisitions use the published null Hamiltonian and independently held material clocks. The source counts are (ordinary, collar) = (1/3, 0) and (1/3, 8/33) in the two occupied preparations. The shell gain of 1/4, area radii, material-clock action and null carrier are supplied by this construction. The clock calibration from the ordinary source predicts the held mass length 0.143939393939 in its units. At static radii the lapse ratio gives a square frequency ratio of 141/142 on the ordinary outward link and 1527/1546 on the held link. Neither held off-axis frequency enters the calibration. The reciprocal comparison reverses angular momentum and exchanges the named clocks. [Source lottery and exterior action](../../../../interval_echo_published_records/spherical_dust/PROOF.md) · [Exact clock predictions and flat-chord test](test_dust_clocks.py)

Each of the 24 emissions is propagated separately in carrier time. The ray must arrive within $10^{-9}$ radian of its beacon. A separate static null quadrature, transformed to the carrier clock at the same two radii, agrees within $10^{-8}$ time units on each flight. Each local clock rounds its registered $2^{-44}$-unit tick count into $2^{-20}$-unit bins. The table allows one bin per interval and twice the flight-time cross-check tolerance. These are numerical and detector resolution intervals. The equal-radius receiver bearings and combined reciprocal legs also reproduce Bernhard's measured static bearing and proper echo. The dust source-to-metric rule has no demonstrated map to the electric-source stocks, phase gain or booked hands of Reciprocal Seam. [Acquisition and checks](dust_clocks.py)

From the repository root, reproduce the acquisitions and independent controls with

```sh
python -m model.candidate_laws.reciprocal_seam.openwave.row_27.source_response.clocks
python -m unittest model.candidate_laws.reciprocal_seam.openwave.row_27.source_response.test_clocks
python -m model.candidate_laws.reciprocal_seam.openwave.row_27.source_response.dust_clocks
python -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_27/source_response/test_dust_clocks.py
```
