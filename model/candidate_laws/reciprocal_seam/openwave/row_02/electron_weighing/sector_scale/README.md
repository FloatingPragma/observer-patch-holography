# What does a second negative stock change on the rank-49 scale?

A local phase reader compares the negative single at **1557806150** with the same single one dressed exchange away at hub **1557806857**. Changing a neighboring spectator from neutral to negative reduces this hop's energy difference by **one exchange unit**. Four finite banks drawn from the model give a joint 99% interval of **−1.116 to −0.892 neutral-dimer gaps** for the change. The charged gateway has the same electric readings in both experiments. [Detector records](readings.json) · [Calculation](measure.py)

## Preparation and local clock

The Level 202 radius-7904 gateway record supplies the two strict contacts, their receipts and the enrolled routes. The replica uses the rank-49 fractional gradient computed for the earlier phase experiment, its three compensating colour stocks and a second compensated double at rank 36. At rank 49 retain the negative left and neutral right. At rank 36 condition on a neutral or negative left, then bring it to **1557806859** by seven signed whole-stock transfers. Each specified herald pair has weight ¼ on the independent product inputs. The phase experiment uses fresh copies. The archived rank-36 contact recorded a −3 current. Its neutral-left alternative is a replica preparation. Two supplied neutral upper singles fill the hub and the third leaf **1557806862**. All source partners, exterior bonds and independent field appointments are held fixed during the exposure. The Collider replay checks both source columns, the reciprocal currents and the seven transfers. [Source dressing](../../../row_04/released-phase.json) · [Aperture](../../../row_04/phase-aperture.json) · [Collider replay](collider.mjs)

Call the resulting sharp word A. One dressed exchange between the target and hub gives word B. The apparatus coherently prepares (A+B)/√2 using a partial dressed exchange and a local stock phase. It opens all three star contacts together. Every bond contributes its odd-exchange projector (I−S)/2. The guide adds the squared electric flux in thirds divided by 18 per bond. Observers at the hub and target measure the Y quadrature on their dressed pair, recording +1 or −1 on its two eigenstates. The other two leaves supply their terminal sharp stock readings. Every outcome outside the selected pair of complete words counts as zero. A pulse with a local stock phase rotates the two Y eigenstates to opposite stock outcomes. Detector phases, rates, switching, neutral fills and the ability to isolate the junction are commissioned. [Junction generator and clock convention](../../../row_07/filled_junction/README.md)

On a separate fresh replica of the same target gateway an isolated neutral upper and vacancy supply the clock. Starting with the upper at one end, the reversed signed quadrature gives sin(t), with unit initial slope. Here t is the common local exchange action 1/16. The charged detector uses the sign for which its mean is twice the imaginary part of the A,B coherence. Its initial slope is H<sub>BB</sub>−H<sub>AA</sub>, since its real equal-amplitude input populates only A and B. The slope therefore reads the sharp-word energy difference even while both other hub contacts are open. At finite exposure, the counts include charge that leaves the two-word subspace.

| Spectator at 1557806859 | Field work in star units | Contact contribution | Signed energy difference |
|---|---:|---:|---:|
| Neutral upper | 25/102 | 1 | 127/102 |
| Negative lower | 25/102 | 0 | 25/102 |
| Negative lower, added unit energy per adjacent pair of lowers | 25/102 | 1 | 127/102 |

The Collider reads 13/17 and −38/17 electric thirds on the seam directed from the hub to the target, before and after each hop. The star's specified field-energy coefficient 1/18 converts the change in squared flux to 25/102 in star exchange units. The six-address flight uses coefficient 1/36, which would give 25/204 for the same two flux readings. [Flight calibration](../dispersion_scale/README.md)

Each unlike stock pair contributes half an exchange unit on a sharp word. With a neutral spectator the hop changes the number of unlike contacts from one to three. With a negative spectator the count stays at two. The changed interaction keeps every hop, port label and signed field update, and treats all three arms alike. It restores a unit of diagonal energy when two negative stocks become adjacent. Its signed pointer slope interval, 1.16588–1.32494, is disjoint from the ordinary two-negative interval, 0.19988–0.29611. These are intervals in exchange units before dividing by the neutral clock.

The counts are model samples of the commissioned coherent evolution. The Collider reproduced the sharp gateway and stock records. The signed pointer probabilities were calculated by an order-12 rational expansion of the density matrix and checked by an independent complex matrix exponential. If the Hamiltonian has spectral width at most W, centering it bounds the commutator norm by W. The integrated Taylor remainder bounds each projector error by (Wt)¹³/13! and certifies the rounded probabilities used by the sampler. For the odd signed reading the error of the initial-slope estimate at t is at most W³t²/6 before sampling. The simultaneous Hoeffding intervals use 8,388,608 simulated shots per conditional bank and retain all three terminal outcomes. [Born-law replay and error budget](measure.py) · [Independent check](test_measure.py)

## Can formation work fix the remaining energy?

The two births, the neutral clock and the changed spectator can all enter the same set of energy equations. For the two possible spectator heralds the respective rank-36 birth electric works are 0 and 1/6. The rank-49 birth electric work is 25/102 for both. In each birth an ideal material-work meter, after accounting for the field, support and contact energy, would give the combination B = upper + lower − double − vacancy. The birth and its two distinct daughter locations give the same coefficient row. The neutral dimer measures the odd–even exchange gap while its total number of uppers stays one.

Even granting that ideal birth meter, a zero vacancy energy and the intrinsic charged–neutral splitting g, the joint system has rank four on the five unknowns (vacancy, upper, lower, double, exchange gap). For **any** granted B and g, both (0, 0, g, g−B, 1) and (0, 1, g+1, g+2−B, 1) give every birth, staging, clock and source-conditioned hop comparison. The same constant shift of each weak constituent cancels from the full terminal probabilities, including leakage. An independently measured absolute upper cost would raise the rank to five. The isolated dimer only supplies its exchange frequency. These records measure a neighboring excitation's contribution to local exchange work. The vacuum-referenced rest energy of the negative single remains undetermined on this apparatus. [Measured constraints](readings.json) · [Exact rank and state-vector tests](test_measure.py)

Run these checks from the OPH root.

```sh
python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.electron_weighing.sector_scale.measure --verify
python -B -W error -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/electron_weighing/sector_scale/test_measure.py
node model/candidate_laws/reciprocal_seam/openwave/row_02/electron_weighing/sector_scale/collider.mjs /path/to/large-defect-collider
```

The Collider revision is `137ed066329209f82bab318f26ec8f11eb942359`. The replay checks the engine and electric reader digests. The [manifest](../../../../runs/level202-r7904/manifest.json) has SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
