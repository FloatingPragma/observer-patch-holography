# Three configurations distinguished on one observer’s clock

**Observer 7 receives a payment from observer 0 on its first, second or third receipt.** The three preparations release exactly two unmarked units. Their starting separation around a five-sector corner predicts the reading. Both units can remain on the ring while their separation changes. Their fate under transport tests whether that distinction could identify a charged-lepton family. [Plan and controls](PLAN.md) · [Clock books](timing.json.gz) · [Independent reader](report.py)

## What reaches the detector

Register numbers are twice the physical triangle number plus its lane. Here 0 is observer 0, and 7 is on triangle 3, lane 1. One unit starts at 0. The other starts at the same register, or two or four directed contacts behind it. Both lanes’ ready doors initially point around the corner in the same sense. On a first payment a working station advances its ready door. On its second payment 0 uses its next side and sends to 7. Two independently funded pilots also pay 7, from 2 and 4. All three payers are identified from actual unmarked receipts. The pilots and pair start together in the opening. There is no further funding during the reading.

| Preparation | Initial unsigned separation on the five sectors | Payers on 7’s credits 1, 2 and 3 with the first calibration |
| --- | ---: | --- |
| Both units at 0 | 0 | **0**, 2, 4 |
| Second unit two directed contacts behind | 2 | 2, **0**, 4 |
| Second unit four directed contacts behind | 1 | 2, 4, **0** |

The pilots traverse three and five contacts. Where two arrivals coincide at a service opportunity, 7 takes the pilot before 0. Reversing priority gives ranks **1, 1, 2** for the ticket from 0. Shortening both pilot paths by two contacts, with the same last payers and the reversed priority, restores ranks **1, 2, 3**. The same shorter pilots at the original priority give ranks **2, 3, 3**. A second unit on a disjoint one-contact guide gives the same two pilot receipts as the pilot-only control. Reversing the relative placement moves the earliest disturbance to a different starting sector. In those arms 7 receives no ticket from 0 during the five tested contacts. [Retiming and equal-budget control](calibrated.json.gz) · [Acquisition](meter.py) · [Held calibration](calibrate.py)

In both separated preparations, 0’s complete book through its ticket to 7 is the same word, `00 05 01`. With both units at home the word is `00 01`. With the longer pilots and reversed priority, 7 alone merges the first two preparations, while their records at 0 distinguish them. With the shorter pilots and original priority, two preparations give rank 3, but only one includes a debit between 7’s second and third receipts. Joining 0’s prefix ending at the shared ticket with 7’s prefix ending at its third receipt distinguishes the three preparations on all four pilot and priority settings. These named events provide the two local cutoffs. The common launch stage and pilot paths are supplied. A conversion to seconds remains open.

## Why there are three, and what persists

The twelve original fivefold corners have five sectors each. An unordered pair of sectors can coincide, be adjacent, or be two sectors apart. Proper rotations and exchange preserve this separation. At each corner the five turns about the vertex permute all five placements of each kind. Thus the 180 unordered placements across the corners have exactly three rotation orbits of sixty. A single landing has one rotation orbit. [Single-landing control](../flags/README.md#could-a-landing-itself-name-the-family)

One forward transfer advances one sector and changes lanes. A solo reaches its starting register again after ten transfers. The shorter distance *on the ten-register cycle* between equal-lane starts is 0, 4 or 2 contacts for sector separations 0, 1 or 2. Until a unit revisits an outgoing register used by the other, its payments agree with the solo’s payments. At a shared start the second unit immediately takes the next door. For separate starts the first altered issue is one contact after reaching the other’s initial register.

All **360** paired releases were compared to their corresponding solo books, for all twelve corners, all fifteen unordered placements and both senses of turn. In all **120 trials per separation**, the first differing directed payment occurs at contact depth **1, 5 or 3**, respectively. Contact depth enters the locality proof. At 7 the separate pilot apparatus measures the effect on a receipt clock. [Paired and solo records](flights.json.gz)

Some altered payments go to an exterior vacancy or collector. Others stay on the ring. Before either unit has left the ring, the records show changes from separation **0 to 2**, and from **2 to 1**. A scalar species assignment depending only on the pair’s present unsigned separation must have a single value if it is to be conserved across all these preparations. The earlier notebooks still distinguish the initial preparations. Internal degrees of freedom, coupling to an electric probe and rest energy remain open.

There is also a statistics test for this interpretation. Suppose each sector were one spatial orbital and both incident units were electrons in the same spin state. Antisymmetry would remove the five double occupations at each corner, leaving only the two separated rotation orbits. The actual coincident input gives a distinct two-payment response. Opposite spins or additional orbitals would change the comparison. No common spin preparation has been established here. [Statistics premise S4](../../../../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L1112) · [Pauli exclusion](https://openstax.org/books/college-physics-2e/pages/30-9-the-pauli-exclusion-principle)

**Six-sector control.** The regular six-triangle recoil ring near physical home 1000 splits into two separate six-register circuits under the same sector advance and lane flip. Equal-lane starts at odd separation initially lie on different circuits. In all 18 odd-separation trials the paired directed counts equal the sum of the two singles through clearance. Co-location and separation 2 first change the counts at depths 1 and 3. [Six-sector records](hexagon.json.gz) · [Geometry of the recoil ring](../../energy/recoil/README.md)

## Preparation and reproduction

After these same clocked flights a paid query at 130 stations distinguishes all three spatial patterns. Each pair yields precisely two additional recoverable units above its pilot baseline. [Deposit measurement and controls](work/README.md)

For the survey both lanes of the five ring sites have one resident. The exterior working registers are vacant and all source marks are muted. The detector adds the funded pilot paths. The six-sector control uses the same resident and vacancy rule on its ring. Each acquisition computes physical Level 202 contacts, executes the native repair on two differently sized neighborhoods and compares the books. Every paid contact leaving the finite computation terminates at a physical collector. The vacant exterior cannot initiate a payment. The clock experiment covers its five-contact prefix, and the ring surveys run to clearance. These facts give the domain on the complete sphere. The default stock-four opening would be a different preparation.

Run `python3 -I -S -B report.py` here to decode the four archives. Reacquire them with `python3 -B flights.py`, `python3 -B meter.py`, `python3 -B calibrate.py` and `python3 -B hexagon.py`. The native scripts require Python 3.11 or later, NumPy and a C11 compiler. [Scored readings](readings.json)
