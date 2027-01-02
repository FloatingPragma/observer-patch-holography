# A later pulse loses one cycle on the same clock

**2a and 2b · Level-indexed repair v0.1 · OW-03 and OW-27 · Retrospective.** On the two bounded Level 202 patches, U sees five cycles after a launch at X's third receipt. Launch at X's ninth receipt instead. U sees four cycles, with the **same final clock mark**. A timing comparison on fifteen books shows that U's primary intervals stay regular well past the loss of the signal, even if the response time depends on who paid. Transferring that rate between launches requires an explicit assumption.

[Count the jobs](OUTER_PAYERS.md) · [Launch and controls](TURN_PAIR.md) · [Three extra books](outer_payers.json.gz) · [Timing reader](pulse_rates.py)

## What ends when?

Use all twelve instructions on opening 3 from [the local pulse experiment](TURN_PAIR.md), both priority orders, the two bounded Level 202 placements (collars 28 and 32) and the complete Level 5 sphere. Once the last launch attempt is over, the original runs to settlement with no more commands. U is 65180 on the patches, 2034 on the sphere. $P_k$ is its $k$th receipt from P, respectively 65157 or 2045. Count U's issues strictly between $P_k$ and $P_{k+1}$. This part uses no arrival-time assumption.

With no pulse the first fourteen counts are all three. After one pulse the counts are three up to the indicated start. From that point they repeat **4, 2**, returning to three at the indicated stop and remaining three through interval 14. Each column uses the same count rule. For example the first line alternates from $P_2$ to $P_{12}$ on either patch. The interval starting at $P_{12}$ then gives three.

| Trigger at X | Start index | First three after start, patches | Cycles | First three after start, sphere | Cycles |
|---:|---:|---:|---:|---:|---:|
| 3 | 2 | 12 | 5 | 8 | 3 |
| 6 | 3 | 13 | 5 | 7 | 2 |
| 9 | 4 | 12 | 4 | 8 | 2 |
| 12 | 5 | 13 | 4 | 7 | 1 |

Both priorities agree. The number of cycles varies even for the same starting phase and the same two instructed payments. This rules out a fixed lifetime in observed cycles from the first changed interval on this apparatus. It does not identify what ends the response.

## Which intervals repeat?

Adopt the [door-dependent timing model](DOORS.md). Give the members of one intake a common arrival date. At each station $u$ the wait $h_u(I)$ depends on the entire unordered set $I$ of incoming neighbours, and the flight $f_{uv}$ depends on the directed link. A payment from intake $i$ to intake $j$ at the next station imposes
$$
 t_v(j)-t_u(i)=h_u(I)+f_{uv}.
$$
The [exterior test](OUTER_PAYERS.md) uses a different premise and needs no common arrival date.

Use the eighteen recorded books except X, H and V. Those three contain the special launch or its immediate reception. In particular [H's payment at V](RETURN_PATH.md) stays last when priority reverses. No timing equation dates such a launch. Keep outside payers in the observed intake sets, leaving outside dates free. The reader checks both priorities on the retained books. It uses payments with both intake indices in 1 through 80 and matches endpoints, ordinal and payload. These are the actual pulse records, separate from the [31-observer calibration on other openings](paired_arrival/README.md).

Call the first gap from P to S at U $R$ and the next gap from S to P $L$. Match each return USU or UPU starting at the first intake until the route condition fails or leaves the panel. Within every run, each gap equals the one two positions earlier.

| Placement | Payments over twelve instructions, priorities paired | Consecutive gaps per instruction |
|---|---:|---:|
| First patch | 12,216 | 58 |
| Second patch | 12,210 | 60 |
| Complete sphere | 10,794 | 26, or 28 for two consecutive successes |

Thus the primary interval $T=R+L$ repeats and every full cycle of U's job count takes $2T$. The timing window includes the first return to three on every single launch. A change of this clock's rate cannot explain the loss of the signal under these assumptions.

## What must transfer?

Within a placement all instructions give the same input sets on the first USU and UPU returns. Use C = 65183, S = 65171, B = 65174 and A = 64130, or respectively 2039, 1941, 1942 and 2020 on Level 5. The two elapsed times are

$$
\begin{aligned}
R &= h_U(\{P,C\})+f_{US}+h_S(\{U,B\})+f_{SU},\\
L &= h_U(\{S\})+f_{UP}+h_P(\{U,A\})+f_{PU}.
\end{aligned}
$$

It suffices to transfer these eight durations between instructions on one mounting to carry the same $R,L$ through the measured windows. No common time origin is needed. Different conditions outside the books could change the durations. Even an arbitrary rescaling for each launch preserves its payment orders.

**Stronger assumption.** Keep all wait and flight parameters in common across instructions at one placement. With the four single triggers alone the midpoint $R=L$ is still free everywhere. The reader constructs positive ordered dates giving $R,L=4096,4097$ on the first patch and sphere, or $4095,4097$ on the second patch. In every case $4096,4096$ also works.

Combining the single trigger at 3 and the double at 3 and 6 forces the midpoint on the first patch and sphere. It remains free on the second patch, even combining all twelve instructions. One fit there gives $4097,4096$. These numbers are examples in arbitrary units. The regular cycle comparison needs neither equal gaps nor this stronger assumption.

**Remove the extra books.** On trigger 9 remove 64130, 65158 and 64140, or 2020, 2046 and 1946 respectively. Keep their payments visible at the remaining receivers. On the second patch, successive spans $P_1$ to $P_3$, $P_2$ to $P_4$, $P_3$ to $P_5$ can now take 16384, 16384 and 16385. The sphere admits 16386, 16386 and 16387. Both also admit equal spans. These examples concern the clock around launch, before the later oscillation has run its course. The first patch still forces equality on those spans without the extra books.

## Check the calculation

Run `python3 -IBS pulse_rates.py` here. The [arrival reader](paired_arrival/read.py) identifies the payments. The [door reader](doors.py) eliminates dates along paths and gives integer equations for durations. For each claimed equality the signed difference reduces to zero. The combined test shares duration variables only after eliminating each run's dates separately. For the alternatives the reader constructs positive waits and flights, solves again for dates, and checks the order of each local book with room for the intervening intakes. This covers the stated panel and leaves absolute time, continuous frequency aliases and the independent energy of the excitation open.
