# Electric work of the three compensating placements

On the same placements at level-13 owners 185 and 1642, the two active-to-reference electric work terms are **0.3** and **0.2** in the commissioned chart's energy unit. The reference-to-reference term is **0.2**. Each resolves away from zero using only independently staged single loads. Returning the charges locally at their own stations gives zero for all three terms within the count bounds. The return location is therefore part of the work calibration. [Design](DESIGN.md) · [Counts and reproducing source](records.json.gz)

## What the observers compare

The source ports are 1 at both owners. Their alternative placements are ports 0 and 5. The enrolled itinerary is the first shortest path in owner-address order. It spans 77 gateways with 936 ports and 2,417 seams. The USB witness records the reciprocal gateway port labels and both copies of each shared sign word used in the instrument. It verifies the original charged-source excerpts separately. The electric register has unit conductance on the booked incidence. It uses one unit of staged marked load plus an equal negative return for each owner. Put both returns at port 11 of owner 185 for the common-return arm, or put the return of each load at its own owner's port 11 for the local-return arm. The native archive records the stations and their contact labels. The static field, return and work meters belong to the commissioned instrument. [Gateway records](gateways.json) · [Original phase grid](../compensated_pair/README.md)

Commission a signed electrical read on each oriented seam with separately staged polarity standards. The two simulated stations each keep $2^{38}$ starts per counter, including every miss. Their six single-load records independently read the three placements at each owner. For one load on each side, denote the two single-load fields by $E_A$ and $E_B$. The calibrated four-load electric work is the difference between the joint, two single and blank energy readings. It is given by the finite quadratic identity

$$
W_{11}-W_{10}-W_{01}+W_{00}=\sum_e E_A(e)E_B(e).
$$

The held terminal energy meter verifies that forecast. A third meter independently compares the signed midpoint loading work in the presence and absence of the other load. On the committed static chart the field is a gradient. Its work against any booked current depends only on the signed divergence of that current. Thus the separately booked return-to-placement current measures the same cross term after subtracting the single-load midpoint reading. The receiver and midpoint meters have separately sampled work standards. [Finite field and current identities](CompensatorField.lean)

| Electric interaction | Common-return estimate envelope | Local-return estimate envelope |
| --- | ---: | ---: |
| Active A and reference B | [0.29660, 0.30339] | [−0.000060, 0.000060] |
| Reference A and active B | [0.19661, 0.20340] | [−0.000060, 0.000060] |
| Reference A and reference B | [0.19661, 0.20340] | [−0.000052, 0.000052] |

The envelopes include the independent signed-field counting allowance for both stations and both reference choices per owner. In the common-return arm the held midpoint work for the active pair lies in [0.29482, 0.30632] over both stations. Applying the three independently read corrections to the held rectangular work reads reconstructs the active electric term in [0.267, 0.334] using propagated intervals. Each pure electric rectangle covers zero. The nonzero active electrical cost therefore cannot be read from the zero rectangle without its three compensators. The edges carrying the two local-return fields have disjoint support on this corridor.

A control adds 0.23 chart energy units of drive work only when both active ports are occupied. All signed field readings remain the same. In the common-return comparison the four held ledger rectangles enclose 0.23 within [0.20750, 0.25311]. The same compensator correction reconstructs total active-pair work in [0.497, 0.564]. The independently read midpoint remains electric. Those two meters distinguish extra drive work from a change of electric reference. All count allowances are simultaneous 99% bounds within the specified detector model.

The experiment calibrates the three **electric** terms in the same four-load work comparison. Transferring this ledger to the bare archived source requires observers to establish the native field coupling, read its actual neutral returns and close the full drive and material work balance. The physical OW-02 claim is Partial. [Finite sourced work theorem](../../../../../../Lean/Geometry/PortChargeMinimalCoupling.lean)

## Replay

From the research root:

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_02.compensator_field
(cd Lean && lake env lean -j1 -DwarningAsError=true \
  ../model/candidate_laws/mamenas_visser/openwave/row_02/compensator_field/CompensatorField.lean)
~~~

Add `--archive '/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129'` to authenticate the gateway excerpts and original charged sources directly.
