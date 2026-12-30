# Can six observers explain their counts by a common inverse-distance law? · OW-20

**Two arrangements admit a three-dimensional reconstruction. A third fails on a reading withheld from the reconstruction.** Six stations took turns receiving the same one-grant source. Each station recorded how many payments it made through its exterior door per launch. When just one exterior neighbour could return a payment, the other readings allowed two predictions for station 0’s response to station 5. Scaled to 816 launches, they were **135.55 or 194.80**. Station 0 recorded **168**. Accounting for the separately measured return at the changed boundary predicted **168** exactly, and **64** at a second withheld station. The prediction allows the positions, unit of length and zero of the response to be fitted anew on that arrangement. [Bilateral books and native acquisition](../README.md) · [Exact reader](geometry.py) · [Replay](replay.json)

### What was measured (2a and 2b)

The six registers on the bounded Level 202 patch, in order, are 32670721, 33358336, 33363969, 33360896, 32674305 and 32676864. We call them stations 0–5 in this experiment. Their counterparts on the complete Level 1 sphere give the same sequences. For each source, let successive one-grant releases clear until the working doors return to their initial settings. The source counts its grants. Each station’s exterior neighbour confirms its outgoing payments. These counts need no common clock. The sustained cycle gives an exact rational response per grant on this preparation. The anchor set was chosen retrospectively for its ability to separate predictions. The calculation blanks the withheld readings in both directions before fitting.

| Preparation of the six exterior neighbours | What the records allow |
| --- | --- |
| All hold the first grant they receive | A three-dimensional fit with second-neighbour and opposite ranges of **1.6050** and **1.8911** times the neighbouring range. |
| All can forward a grant | A different three-dimensional fit with ratios **1.5726** and **1.8636**. |
| Only station 0’s exterior neighbour can forward | Neither placement of station 5 predicts the held 5-to-0 reading. |

### Let the observers choose their ruler

Test the description $G_{ij}=a+b/d_{ij}$ at distinct stations, where $G_{ij}$ is the paid response and $b>0$. The $d_{ij}$ must be the pairwise ranges of six points in Euclidean three-space on that mounting. We supply no layout, equal spacing, planarity or absolute ranges. Each pair exchanges source and receiver. Even if each receiver first chooses its own conversion $1/d_{ij}=u_iG_{ij}+v_i$, the 13 training pairs enforce a common gain and zero. Reciprocity gives one linear equation per pair. The coefficient matrix has rank ten for twelve unknowns, and the two common conventions already span its kernel. This uses a common source standard of one ordinary grant and one response coupling for those sources.

On the two symmetric mounts, write $d_1,d_2,d_3$ for the ranges associated with one, two and three positions around the measured cycle. A realization puts the alternating triples on two equal equilateral triangles, one turned by 60° above the other. It requires $d_3^2=d_1^2+d_2^2$ and $d_2^2<3d_1^2$ for a nonzero height. In the reciprocal formula the squared ratios $(d_1/d_3)^2$ and $(d_2/d_3)^2$ both grow strictly with $G_3-a$, from zero to one. Their sum reaches one at a unique value. The reader brackets it and checks the height on each mount. Independent range measurements could test these inferred ratios.

### Which payment defeats the fit?

Train on all ten unordered pairs among stations 0–4. Five points in three-dimensional Euclidean space have zero four-dimensional simplex volume. Their measured responses make that volume condition an equation in the remaining zero $a$. Only one root gives positive distances and a positive semidefinite Gram matrix. Next use station 5’s three responses with stations 1, 2 and 4. These give its two possible placements on opposite sides of their plane. **Neither direction of 5↔0 or 5↔3 enters this calculation.** In units of 816 times the per-launch rate, the predicted interval for 5→0 lies strictly between 135.54 and 135.56 for one placement, and between 194.79 and 194.81 for the other. Station 0 recorded 168 outward payments during the 816 releases at station 5. Exchanging roles gave seven during 34 releases. [Withheld-pair calculation](held.py)

There is also an exact check that bypasses numerical fitting. The five-point Cayley–Menger determinants for rosters 01234 and 01235 must vanish at the same offset. After removing distance poles, the two numerator polynomials both have degree 24. Their polynomial greatest common divisor over the rationals is constant, excluding a common root. The reader constructs both polynomials from the books and checks this result exactly.

### Predict both withheld readings from earlier payments

There is a positive prediction for the same trial. On the all-forwarding mount, measure the fraction $r$ of payments to station 0’s exterior neighbour that come back to 0. The source-2 books give $r=1/3$. Take the response $G^0$ on the all-holding mount. Each return at 0 starts an additional release there. The full-turn balance thus predicts the extra launches at 0 per grant at 5 as $s=rG^0_{05}/(1-rG^0_{00})$. It predicts $G^0_{i5}+sG^0_{i0}$ at receiver $i$. This uses the two other mountings, with the changed door identified before comparison. At receivers 0 and 3 the rates are **7/34 and 4/51**, hence **168 and 64** payments in the 816-launch cycle. Both were measured. Reflection symmetry about the changed station also makes these two pairs equal to their reflected partners. The held pair alone cannot uniquely identify the boundary mechanism. [Full measured balance](../README.md)

### What the test establishes

These six observers can distinguish a simple point-source potential from the response to a returning boundary using only paid records. A Coulomb theory with the actual boundary conditions could give a different prediction. The measured quantity here is an exterior payment rate. To establish electric force, the observers still need work on a separately calibrated test charge, independent range readings on the same preparation and, for the strength claim, a prediction of the coupling. OW-20 remains Partial.

Run `python -IB geometry.py` in the reference-law environment with SymPy to verify the source and receiver records on both mountings of the screen and all three experiments.

A [separate work-range survey](work/README.md) at these six stations tests the Coulomb fit and its extension to positive massive components.

Fifteen bilateral work ranges predicted two independently purchased jobs in a new mounting. The two-catcher forecast was public before the experiment. [Range survey and prices](work_ruler/README.md)

On the same six stations, two mounted clocks predict delayed replies and measure the length of a guided circuit. A single caller and reflector can give three different trip times at their one independently measured work range. [Held clock and circuit forecasts](echo_calibration/README.md)
