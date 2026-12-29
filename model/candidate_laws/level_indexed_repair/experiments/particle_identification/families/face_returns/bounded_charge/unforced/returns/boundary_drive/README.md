# Two independently applied drives at the three-sign target

The net number of payments **from 3225 toward 3048** was **+153** on one boundary drive and **−6** on another. The initial signs at the target were never used to choose a door during either run. A finite response theorem predicts both signs for *every* starting ready-door configuration of this saturated chart. On the actual stored-sign preparations the same currents flow before and after the three measured signs appear. [Natural signed readings](../README.md) · [Earlier source and two outlet meters](../../../outlet_fraction/two_meters/README.md)

### 2a, 2b · The applied drive and local crossings

Prepare the 6,426 working stations of the bounded Level 202 chart with one resident each. Sort the 430 collecting doors by working payer and then door. Select either every second door starting with the first, or the first 215 doors. Supply 8,192 grants to the **working payer per selected door** and let service clear. The common inactive collector supplies no reverse payment. For each bond count the actual tickets from neighbour to 3048 minus those from 3048 to the neighbour. The two endpoints independently sign each working transfer.

| Funded panel | Net from 3225 | Net from 3227 | Net from 2877 | Collected grants |
|---|---:|---:|---:|---:|
| Blank | 0 | 0 | 0 | 0 |
| Alternating | +153 | +134 | −287 | 1,761,280 |
| First half | −6 | +18 | −12 | 1,761,280 |

Each nonblank row sums to zero at the unfunded centre. Independently, one third of the local issue count gives $T_u$. The three differences $3(T_v-T_{3048})$ were (460, 401, −861) and (−17, 56, −37). The panels used 78,957,734 and 109,071,746 paid contacts respectively in the standard calibration. Both restored one resident per worker. These observations concern integrated transport over a clearance. No clock interval was interpreted as a second. [Native records](books.json.gz) · [Bilateral decoder](native_read.py)

### The same drive before and after the three signed marks

Return to seed 1480 at 3048’s credits 769 and 771. Park its sole surplus at the inactive collector on each copy. The two histories have the same working stocks. The later chart has the measured change of −1 at each of three stations. Apply exactly the same 8,192-grant-per-door programs as above. Both dates give **the same six net currents in the table**, the same counts on all 430 collecting doors, and the same signed flow on every working bond. The earlier chart made four extra payments in each driven run, one each way on both of the two backtracks. On alternating outlets the two gross totals were 78,960,357 and 78,960,353. On first-half outlets they were 109,074,803 and 109,074,799. The native reader checks both endpoints' accounts through the original gate and the driven clearance. A difference in local work histories is detectable, even when the calibrated stationary current has no memory of it. [Same-history raw books](same_history/books.json.gz) · [Observer checks and integer comparison](same_history/read.py) · [Finite cancellation and vacancy control](../remote_probe/README.md)

### Why a changed hand cannot reverse these predicted signs

Let $A$ be the grounded three-door Laplacian, with the absorbing exterior set to zero. For each choice of outlets, $b_u$ counts the selected doors at $u$ and $Ah=b$. The same $h$ is the independently defined fraction for a point source counted at those outlets. Here the *drive* is distributed and the *readings* are interior. After $L$ grants per selected door, let $e_{uk}$ be the actual count of issues on door $k$ less $T_u$. These three residuals sum to zero and are known from local books. Work conservation at $u$ gives $[A(T-Lh)]_u=\sum_{v,k:t(v,k)=u}e_{vk}$. For the edge $v-u$ solve the unit-dipole problem $Ap=\delta_v-\delta_u$. Symmetry of the grounded chart gives the exact error in the predicted $T_v-T_u$ as $\sum_{x,k} e_{xk}p_{t(x,k)}$.

At a worker, all full turns cancel. One additional issue gives the chosen neighbour potential minus the mean of the three, and two give the negative deviation of the omitted one. Summing the largest absolute deviation at each worker therefore bounds the error for **all** hands. For net bond counts add +1 to the single directed $v\to u$ probe coefficient and −1 at $u\to v$ before centering. The [integer barriers](certificate.py) verify both calculations. For the weakest edge this confines its actual net crossings to integers from −10 through −2 on the first-half drive, and 149 through 158 on the alternating one. This prediction is independent of the observed crossing counts.

At the cut with three equal local ternary differences, the real additive inventory of a given outlet panel instead has increments $h_{3225}-h_{3048}$ at 3048, $h_{3227}-h_{3048}$ at 3227 and $h_{2877}-h_{3048}$ at 2877. This follows by summing each of the two measured outward and return pairs and using harmonicity at 3048. On alternating outlets those three coefficients are about (+0.01872,+0.01636,−0.03508). On first-half outlets they are (−0.000697,+0.002236,−0.001539). The drive and the registered sites thus give real, sign-resolving readings with zero total. Which field is the electromagnetic field that couples to the moving excitation remains an open physical identification.

Run `python3 -IBS native_read.py` for the paid local and boundary accounts, `python3 -IB certificate.py` for the uniform predictions using SciPy and checked integer inequalities, and `python3 -IB acquire.py` to reacquire the three original panels.

Run `python3 -IBS same_history/read.py` for the two paid natural gates, `python3 -IB same_history/read.py --certificate` to compare the currents to the uniform bounds, and `python3 -IB same_history/acquire.py` for the four source-gated drives.
