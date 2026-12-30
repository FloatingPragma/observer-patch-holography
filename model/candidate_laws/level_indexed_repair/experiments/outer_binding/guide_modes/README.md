# Moving two sources changes which spatial patterns ordinary repair can sustain

**OW-31 · Observer measurement and agreed transfers (2a, 2b).** Thirty-one neighbouring stations count the jobs they pay. At two sites an adjacent resident can send a grant back into the line. Move those sites from positions ±3 to ±4 to ±6, keeping the centre and the collectors fixed. At ±4 the stations can sustain an antisymmetric standing pattern with exactly one additional input grant per extra full turn, with an equal withdrawal on the opposite side. The same recipe fails at both other spacings. A second experiment, launching only at one site, independently resolves the sign of this change. Both results repeated on a complete Level 3 sphere and on a bounded Level 202 mounting. [Plan and controls](PLAN.md) · [Replay](replay.json)

A [free separation and reunion](escape/README.md) on this same ±4 guide moves one payable job three contacts from the Level 202 source and back with zero additional science grants. An intervening side receiver controls the return even with the +4 source closed.

### What the stations measure

One resident at each working station leaves its next grant free to travel. Give an extra unit to one station and let ordinary repair clear. The final catcher keeps that unit and can spend it with one more grant. The next launch uses matched stocks and vacant catchers, retaining the working doors reached on the preceding launch. Every traversed contact has a payer's entry and the matching recipient's entry. Each observer counts jobs on its own three doors. Comparing their ledgers gives the spatial total and each individual payer–recipient match. A *full turn* means one payment through each. The comparisons use these local counts and their matched transfers. The preparation supplies the line, side residents, opening doors and repeated launches. [Layout](layout.py) · [Native acquisition](acquire.py) · [Independent reader](read.py)

First buy a flat number of full turns everywhere. On a separate copy buy more on the right and fewer on the left, increasing linearly from zero at the centre to a peak at the right source, then falling linearly to zero just beyond the end. Treat the difference of these two nonnegative campaigns as the signed measurement. Try moving extra input grants from the left source to the right. Each candidate spends exactly the same total grants. To pass, **every working door must perform the requested work and recover its start setting**, including the two side residents.

| Source positions | Peak change in requested turns | Extra grants to move left → right | Spatial modes costing less than one grant per turn |
|---|---:|---:|---|
| No side residents | — | — | None |
| ±3 | 39 | +3 | One even |
| ±4 | 12 | **0** | One even. The odd mode costs exactly one |
| ±6 | 30 | −2 | One even and one odd |

The entries +3, 0 and −2 were the unique successes among eight bids each on both mountings. At ±4 the target rises by three turns per station up to position 4 and then falls by one per station. Inputs and work then have precisely the same signed profile. This is a measured stationary response of a prepared finite guide.

### Can one source reveal the change?

Give **all 4,096 grants to one source**, one free flight at a time. Repeat at its mirror on an independent copy. No shaped input is used. Each station reports its total jobs divided by three, even if its last turn is unfinished. Weight these reports by the same odd profile scaled to peak one, orient the sign toward the source, and subtract 4,096. An incomplete final turn is the only uncertainty in the prediction below. The interval endpoints shown here are rounded outwards. Columns in each measured pair correspond to left then right launches.

| Spacing | Predicted interval | Complete Level 3 | Level 202 patch |
|---|---:|---:|---:|
| ±3 | −187.81 to −142.17 | −164.44, −164.62 | −163.62, −164.60 |
| ±4 | −23.12 to +23.12 | +0.47, +2.03 | +0.78, +2.97 |
| ±6 | +120.12 to +166.90 | +145.54, +146.02 | +145.43, +146.16 |

The one-source reading resolves the two sides of the threshold. At ±4 the exact equality comes from the restored-door measurement above. The even-profile readings were positive for both launches at every spacing, as forecast. [Complete-sphere receipts](level3.json.gz) · [Patch receipts](level202.json.gz)

### Why the sign changes

Write $x_j$ for the number of trips through each door of station $j$ after complete turns. Its neighbours on the line pay it $x_{j-1}+x_{j+1}$. An empty exterior neighbour stops a flight. A resident side neighbour pays one of every three incoming grants back into the line when its own door closes a full turn. With $x_{-16}=x_{16}=0$, the required source vector is therefore

$$g_j=(A_r x)_j=3x_j-x_{j-1}-x_{j+1}-\tfrac13\mathbf 1_{|j|=r}x_j.$$

For the bare guide omit the last term. On these mounted openings the completed-turn budgets are attainable whenever the proposed counts and inputs are nonnegative integers and the side counts close. To see this, stop each payer after its proposed count. A payer that has exhausted that count cannot be the first to exceed it under free execution, since it has received at most its budgeted incoming work. Any unpaid jobs at clearance would form a balanced residual flow among working stations. Each such station's last unpaid job uses its original last door. On these openings following those doors always reaches an exterior collector. Balance excludes such a residual. Both the paid contact books and the door readings check attainability directly for the enrolled campaigns.

The unit reference is the one exterior loss per full turn in a uniform empty interior. The finite bare guide has its lowest cost between 1.00963 and 1.00964. Whether a pattern costs less than one is the sign of

$$x^T(A_r-I)x=\sum_{j=-16}^{15}(x_{j+1}-x_j)^2-\tfrac13(x_{-r}^2+x_r^2).$$

Fix $x_r=1$ and choose even or odd reflection. Equal increments minimize the squared differences on any interval with fixed endpoints. The minimum gradient cost is $2/(16-r)$ for the even profile, and $2/(16-r)+2/r$ for the odd one. The rebate is $2/3$ in each case. Patterns vanishing at the tips have positive gradient cost, so at most one eigenvalue per parity can fall below one. The even condition is $16-r>3$, and the odd condition is $r(16-r)>48$. Equality gives the exact unit-cost mode. This proves the counts in the first table from the same local payments.

For a train ending partway through the last turn, each door differs from its station's mean count by at most $2/3$. With $n_j$ the jobs divided by three, the residual in $A_r n-g$ is at most $4/3$ at each site, plus $8/9$ at either returner attachment. The first bound covers the two lateral receipts. The extra bound covers the returner's own unfinished turn and one third of the strip station's unfinished side payment. Solving $A_r h=\phi$ for either fixed weighting profile $\phi$ bounds the weighted error by $\frac43\sum|h_j|+\frac89(|h_r|+|h_{-r}|)$. The reader computes both predictions with exact fractions. [Calculation and receipt checks](read.py)

### What this establishes for OW-31

The spacing predicts an additional low-cost spatial response on ordinary repair without an installed radial Hamiltonian. These eigenvalues have units of source grants per turn. On the same preparation, a frequency on an observer's clock and a spectroscopic energy calibrated against separation work still need to pick out the same modes. The present pair of side residents and the independently clocked two-input return at source 389 are different preparations. A [clocked follow-up at ±4](timed/README.md) predicts which returning grants will reach the central catcher between its third and fourth paid ticks. The order of earlier launches changes the arrival histogram at fixed source doses. The mounted optical lines provide a comparison with known apparatus. The required native hydrogen-like series remains open. [Conditional return and local prices](../../../openwave/pair_release/transient_work/README.md) · [Mounted lines and measured separation threshold](../../energy_closure/work_spectrum/separation/README.md)

Run `python3 -IBS read.py` to independently match the paid books and check all 34 settings per level. In the reference-law scientific environment, `python -IB acquire.py` re-executes every free release and compares both archives byte for byte after decompression.

A separate flat purchase predicts the ratio of even and odd excess work from either point source. Removing the side residents reverses both excesses at the unchanged detector settings. [Prediction, four readings and source-removal controls](work_ratio/README.md)

Two exterior receivers buy jobs in pairs. Switching which side station is occupied changes the predicted number of paid pairs on held releases. Different odd-mode readings can still produce identical sale receipts. [Paired purchases and controls](paired_buyers/README.md)

The work response predicts which source launches first reach the opposite attachment. A separate local buyer resolves a one-grant disagreement with fixed cadence at receipt 2,256. [Distant purchase forecast](opposite_attachment/README.md)
