# A local work store reads the key at two different booked ranges

A single pickup initialized with a calibrated phase reference reads a fresh private key in its own store energy on the supplied spanning-face action. The first key arrives at **field step 2** both at the adjacent owner and at a held owner three gateways away. Independent echoes and retained markers distinguish **one from seven** offered contacts between the same ports. The local-triangle action gives zero key contrast. These are observer comparisons on the certified level-202 optical return circuit. [Frozen design](DESIGN.md) · [Work, range and archive records](records.json)

## Read the source key without a second report

Source row 7,961,447 port 10 and pickup row 7,961,450 port 8 are the original marked return endpoints. For the held farther pickup use the outgoing port 0 at opposite row 7,961,437. The enrollment verifies the six reciprocal gateways and checks 29,760 archived comparison bits and 2,880 archived terminal bits. The paired ordinary source-turn and parked-turn replays also agree on the complete local pickup material readings at both addresses on all 320 held appointments. These are the archived preparations and the paired model interventions from the optical replay. The two field actions, source circulation, local work-store probe and its bias are separate supplied instruments on these same addresses. [Original return archive and verification](../../row_11/large_slice/boson_search/closed_return/README.md) · [Field support comparison](../../row_11/large_slice/boson_search/cross_owner_field/README.md)

The source independently chooses either orientation of a local circulation. Its store pays 1/2 model energy unit on each key. The pickup has a separately calibrated amplitude $b=1/4$. At the nominated appointment a reversible rotation mixes its store with the incident midpoint amplitude $f$. Its energy reading relative to the independently calibrated vacuum baseline is

$$
W(f)=\frac{(cb-sf)^2-(cb)^2}{2},\qquad c=4/5,\quad s=3/5.
$$

The receiver uses only its local work-store reading and its known bias orientation. No comparison share is sent on the field trial. The shift is negative or positive for incident amplitudes of opposite sign near zero. An unbiased store reads only $s^2 f^2/2$ and therefore gives the same outcome law for both keys. The reversed bias reverses the shift and recovers the key using its own calibrated polarity. Vacuum gives an erasure. The parked switch gives zero store change. Source and pickup work are accounted for separately by the staggered field energy, including when their distinct switches are booked at the same appointment. Their applied currents have zero boundary.

At step 1 the local midpoint gives zero key contrast under either action. At step 2 the spanning action has incident midpoint amplitudes $\pm1/96$ at both pickups and in both directions. The earlier integer-appointment circulation is still zero at this stop. The energy shifts are **−0.00123046875** and **+0.00126953125** model units. Their signs stay outside the ±0.0002 erase band with an allowance of ±0.0001 for the meter error, as separately tested on local references. In each direction and each distance, the two station banks contain 65,536 simulated launches each. The four step-2 signed comparisons across both stations give **524,288 correct local keys** with zero erasures and zero wrong keys under that bounded-error instrument. [Finite work rotation and error margin](LocalPickup.lean) · [Scaled Maxwell work theorem](../../../../../../Lean/Screen/ScaledMaxwellStability.lean)

## Two reachable addresses, two clocks and an identical first key event

| Pickup | Reciprocal keyed half-return offers | Material half-return mean, outward and reciprocal | First local key, spanning action |
| --- | ---: | ---: | ---: |
| Adjacent marked return endpoint | 1 | 1.99689 / 1.99925 | Field step 2 in either direction |
| Opposite owner, held port | 7 | 13.99274 / 13.99009 | Field step 2 in either direction |

The range banks are independent of the field runs. The return instrument checks the private key on each booked path. The material instrument records the random wait for each committed opposite-sector marker transfer. Both use the original address and incidence on that circuit. [Ranging protocols](../relay_cut/README.md)

The finite midpoint formula gives $f_2=-h^2 p^\mathsf{T} C^\mathsf{T}C s_0/2$ for unit positive launch, source mode $s_0$, normalized probe $p$ and step $h$. The local-triangle action is block diagonal in the owners, with both pickup blocks undriven. The extra spanning face gives normalized cross pairing $-1/3$ for each pickup at $h=1/4$. It therefore gives the observed simultaneous key availability even at the distinct survey ranges. The result qualifies a local receiver whose key needs no passed share on the declared field construction. The timing relation comes from the supplied shared operator and gives no independently calibrated physical distance. A native interior charge-work claim requires measuring that coupling and range, and tying the measured source to the charged preparation on the same construction. [Cross-owner coupling premise](../../row_11/large_slice/boson_search/cross_owner_field/ReceiverSupport.lean)

From the RER root, replay from the certified archive excerpts.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_20.local_work_pickup
(cd Lean && lake env lean -j1 -DwarningAsError=true \
  ../model/candidate_laws/mamenas_visser/openwave/row_20/local_work_pickup/LocalPickup.lean)
```
