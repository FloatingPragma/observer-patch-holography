# Does the large-dose ruler still see the source?

The released surplus follows **20 → 115 → 124** with a retained three-grant C source and on its vacant control. C's independent job price is one extra grant on the first preparation and two on the second. At 96 grants the last leg turns inward toward C on the work ruler in both cases. At the [preregistered 384-grant dose](PLAN.md) both legs move outward. **On either finite collar, both occupied and vacant sources have exactly the same limiting work ranges.** The second leg stays outward for every sufficiently large dose.

Each entry gives the change in **squared** reciprocal work range to C on the first and second legs. The sign also applies to the range itself. Each of 20, 115, 124 and C buys the survey on a separate copy at release, after arrival at 115 and after arrival at 124. For each arm and dose, all three cuts give the same measured matrix after subtracting the freely finishing comparison. The [original flight, source bids and lower doses](../README.md) supply the controls.

| Dose and collar | Occupied C | Vacant C |
|---|---|---|
| 24, either | +1/18, +1/72 | 0, +1/36 |
| 96, either | +11/144, −1/288 | +7/96, −1/144 |
| **384, width 14** | **+7/96, +1/288** | **+29/384, +1/288** |
| **384, width 18** | **+5/64, +7/1152** | **+31/384, +5/1152** |
| Large-dose limit, width 14 | +0.07824055, +0.00373677 | Same |
| Large-dose limit, width 18 | +0.08317747, +0.00505000 | Same |

### Why occupancy disappears from the limit

On a fixed absorbing collar let $L=3I-A$ for its symmetric working adjacency matrix, and $G=L^{-1}$. The [grounded ruler calibration](../../../../../../../../../../../../../../../particle_identification/propagation/ordinary_front/single_issue/unprepared/concurrent_clock/segment/range/README.md#a-held-prediction-for-changed-hands) converts the additional issues $u_i$ at $i$ after $N$ grants at $j$ to $H_{ij}=u_i/(3N)$. The finite funding theorem permits the mobile unit to finish before adding the survey grants when computing those totals. On this settled comparison, stock at each station can stay unchanged or increase from zero to one. Each complete turn distributes three issues evenly. At most two doors per station contribute a remainder.

Writing $v$ for the vector of filled vacancies and $r$ for incoming deviations from complete turns gives $Lu/3=N e_j-v+r$. Hence $H_{ij}\to G_{ij}$ on this fixed graph. The limiting squared range between $i$ and C is $G_{ii}+G_{CC}-2G_{iC}$. Both preparations have the same working graph and drains. Increasing the collar changes that graph and therefore can change its limiting distances.

### An all-dose check with vacancies

For a leg $x\to y$, pair the $y,x,C$ purchase columns with the three dipole potentials $G(e_y-e_C),G(e_C-e_x),G(e_x-e_y)$. For each potential $\phi$ the absolute vacancy term is bounded by the larger of the sums of its positive and negative parts. At a station the one-door remainder contributes one payee’s potential minus the three-payee mean, with potential zero at a drain. A two-door remainder is the negative of the omitted door's contribution. Sum the largest absolute deviation over stations, then sum these bounds and the vacancy bounds over the three dipoles. This bounds $N|\Delta D_N-\Delta D_\infty|$ regardless of starting door or vacancy pattern.

| Collar, leg | Certified interval for limiting squared-range change | Uniform numerator bound, rounded up | Sufficient dose |
|---|---|---:|---:|
| 14, first | [0.0782405435, 0.0782405466] | 87.86485 | 1,124 |
| 14, second | [0.0037367678, 0.0037367707] | 93.19019 | 24,939 |
| 18, first | [0.0831774648, 0.0831774693] | 103.60857 | 1,246 |
| 18, second | [0.0050499955, 0.0050499999] | 109.94645 | 21,772 |

Thus **every dose of at least 24,939** suffices for both signs on either collar; smaller ones can also succeed. The finite 384-grant values still resolve a source difference. The limiting ruler keeps the contact network and its absorbing boundary while losing that contrast. This rules out attributing the limiting signs on this shared path to the occupied source. Calibrated proper range, elapsed time and the response of a freely falling body are separate requirements for OW-26.

Run `python3 -ISB read.py` to check the bilateral survey books, the exact original cuts, and the integer certificates. The checker verifies a path to a drain from every working station, a positive barrier with $L b\ge1$, and integer componentwise bounds enclosing each Green column by the discrete maximum principle. Floating point proposes the witnesses; all certification uses integer or rational arithmetic. In the simulator environment, `python -IB acquire.py` reacquires both collars and the [native books and witnesses](books.json.gz).
