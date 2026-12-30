# Can a funded source be identified from the direction of one free turn?

On bounded Level 202, observer 9 released one grant. Observer 18 received it and made the next payment. After a 96-grant pulse from 0, it paid 7. After an equally strong pulse from 5 or 7, it paid 35. The first transfer was identical in all three releases. The independent source-only books gave the same outward total of 96 across each of four enclosing cuts.

To compare directions, the buyers measured the distances from the incoming pair, both source positions and the next payees. Take the direction from the alternative source T toward S and remove the component pointing along the common incoming leg. A positive reading means the probe turned to the S side of its incoming line on that axis. A negative reading means it turned to the T side. The two signs below belong to the releases after funding S and T respectively. Each row used a separate copy for each measurement. [Registered finite-purchase forecasts](PLAN.md) · [Earlier free-flight records](../README.md)

| Level / opening | Dose at either source | Launcher | S versus T | Common transfer | Next payees | Signed readings on blank 384-grant ruler |
|---|---:|---:|---|---|---|---:|
| 202 / 1477 | 96 | 9 | 0 vs 5 | 9 → 18 | 7 vs 35 | +0.067282, −0.025002 |
| 202 / 1477 | 96 | 9 | 0 vs 7 | 9 → 18 | 7 vs 35 | −0.162941, +0.039305 |
| 202 / 1477 | 96 | 2 | 3 vs 7 | 2 → 9 | 20 vs 18 | +0.019048, −0.158818 |
| 2 / 2026 | 24 | 12 | 7 vs 65 | 12 → 25 | 30 vs 2 | −0.026626, +0.116364 |
| 3 / 2026 | 24 | 12 | 7 vs 257 | 12 → 25 | 30 vs 2 | −0.027628, +0.113619 |

Each of the two source-treated rulers reproduced every predicted sign. All **30 prospective signs passed** on 71 independently purchased columns. The unit is squared work length because the source axis has its measured length. Normalizing the axis preserves the signs. An incoming velocity has zero component on this axis. Dividing each outgoing component by any positive duration preserves its sign, even if the two elapsed times differ. The complete Level 3 flights also have the same final catcher, 267. No elapsed seconds or acceleration magnitude was assigned. [Held purchases](bids.json.gz) · [Signed receipt and range checks](read.py)

We checked the limiting work ruler across the full selection of 288 equal-dose source pairs. Seventy-nine have a first fork after a common ingress, two working payees and both source positions off that ingress. In **7** of those comparisons, both releases turn to their own source's side; in **4**, both turn to the alternative's side. In **53**, one release retraces the incoming edge and has zero transverse signal. In the remaining **15**, both turns have the same nonzero sign. The five rows above were selected from the earlier published paths. The complete counts carry no assumption of random sampling. The two Level 202 comparisons at launcher 9 use the same two payees and share the entire source-0 release.

## Why a single positive turn can point toward every source

On the limiting work ruler, squared distance equals effective resistance on the finite reciprocal contact network. Include the shared collector as a vertex. Ground the receiver J. The scalar product of the work-space vectors from J to U and from J to S then equals the potential at U for a unit injected at S and withdrawn at J, by polarization of the resistance distance. Call this value K(U,S). Removing the incoming line gives

$$
K(U,S)-K(U,A)K(A,S)/K(A,A).
$$

Here A was the previous payer. Subtraction adds just enough of the potential of a unit at A to make the result zero at A as well as at J. At every other vertex the result solves the network equation for a unit injected at S. The finite minimum principle therefore makes it nonnegative for **every** reference S. A strictly negative minimum would have to extend through all its neighbours to a ground, or violate the equation at the injection. This applies equally to a sham source that paid nothing. Subtracting the same reading for an alternative T gives the signed unit injection at S and withdrawal at T with both incoming endpoints held at zero. The table tests that source-specific contrast. [Work-ruler limit and hypotheses](../work_range/limit/README.md) · [All pairs, exact integer residual bounds](limiting.py)

## Would a dated central orbit pass through the three payees?

A fixed central force makes one prediction that needs no clock calibration. The three successive probe positions and the source must lie in one plane. The reason is angular momentum: the force lies along the radius, so its torque about the source is zero. A nonzero conserved angular momentum fixes the orbit plane through the source; zero angular momentum gives a radial line.

In all 30 branch/ruler comparisons the source sits **between 0.791 and 1.107 work lengths outside the plane** through the previous payer, the common receiver and its next payee. Even allowing each of the six squared separations between these four positions to change by **0.16 squared work lengths** cannot make them coplanar. The exact reader certifies a lower bound of 0.24 on the squared vector sum per unit squared norm of zero-sum four-point weights. An error ε in each squared distance changes that sum by at most 1.5ε. Coplanarity would give a nonzero affine dependence with zero squared sum. These measurements exclude the interpretation of this particular free grant as a probe accelerated solely by a fixed point source at the pulse payer on this ruler, whatever values one assigns to the time intervals, mass or gravitational constant. The check uses previously published routes and new ruler books; coplanarity was tested after acquisition.

Moving the proposed centre does not rescue one of the bounded 202 flights. With 96 paid at 5, the probe visits **9, 18, 35 and later 7** without ever visiting 5. The six squared prices *between those four actual probe positions alone* cannot form a plane within the same 0.16 tolerance on the blank, source-0 or source-5 ruler. No stationary point anywhere can generate that whole track by a central force in a flat Newtonian account using those work distances. A different physical distance instrument can test the same four named events.

## Can those same work prices be flat three-dimensional ruler readings?

Each finite distance table gave a positive definite Gram matrix of rank four or five. On **each of the 15 tables**, moving every squared separation by at most **0.11 squared work lengths** still cannot give the chord distances of points in flat three-dimensional space. For a five-point subset the reader certifies that the squared work-vector sum of every zero-sum set of weights exceeds 0.22 times the sum of their squares for nonzero weights. Five points in flat 3D have a nonzero affine dependence. For weights of unit norm, changing each off-diagonal squared range by at most ε changes the squared vector sum by at most 2ε, since the sum of the absolute pair products is at most two. Substituting ε = 0.11 contradicts the certified inequality.

This puts a quantitative limit on using these bought prices *directly* as flat spatial chords. Curved three-dimensional geodesic distances and distances inferred independently from clocked signal returns require their own tests. The free grants here carry a real source-dependent turn; replacement work and source pulse strength still require a common physical calibration to predict an inward inverse-square acceleration or a galaxy-scale excess.

Run `python -IBS read.py` for the 30 held readings and exact rank bound. In the scientific environment `python -IB acquire.py` repeats the native purchases and `python -IB limiting.py` rechecks all source pairs. For each pair the latter verifies integer residuals against a positive barrier for the Dirichlet problem, enclosing the exact signed solution by the finite maximum principle. The decimal values above are rounded for display.
