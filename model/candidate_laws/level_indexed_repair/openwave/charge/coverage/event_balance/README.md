# Two sources, one catcher and nine distinguishable stations · OW-01, OW-12

**What can outlet 35 tell about the source?** After fourteen grants at observer 1 on the complete Level 0 opening 5007, give one further grant to either 0 or 1 on copies of that same settled bank. Outlet 35 writes exactly the same four entries, including their payloads, in both trials. Each of the 38 workers separately measures how many grants it needs to pay each of its three neighbours. Pool those price lists without station names and the starting and ending distributions also match across trials. Keep the names and nine workers can tell the trials apart. [Observer receipts](receipts.json.gz) · [Independent reader](read.py)

## One shared preparation · observer measurements and agreement

Each price measurement uses a disposable copy. Only the enrolled worker may issue a payment. Its unfunded attempt fails. Three grants, admitted one at a time, then buy its three tasks in succession. The order gives its three prices in local grant units. The check pairs every working issue with its receipt, including its payload. Collector 40 is passive, so the last exit is read at the paying outlet. Experimental cuts are designated by source admissions and clearance. Each station dates its own entries.

| Final source | Source notebook entries | Payments to clearance | First affordable door at the 38 stations, before → after (counts for doors 0, 1, 2) | Outlet 35's new word |
|---|---|---:|---|---|
| 0 | 229 → 234 | 40 | (17, 6, 15) → (9, 12, 17) | fc f8 fb f9 |
| 1 | 267 → 270 | 37 | (17, 6, 15) → (9, 12, 17) | fc f8 fb f9 |

Thus *any* fixed detector using just 35's compact word and those two pooled price distributions gives the same answer on both trials. This includes nonlinear calibrations. On two additional preparations the pooled distribution even returns to its own initial value while 35 again collects both grants. Six grants at 0 and three at 1 before the final 0 give (12, 12, 14) throughout the comparison of endpoints. Five at 0 and four at 1 before the final 1 give (13, 12, 13). Twelve and ten stations respectively change their first affordable door within these two releases.

On the shared fourteen-grant preparation the final price lists differ at **0, 1, 5, 10, 15, 16, 27, 31 and 36**. For example, after release a payment at door 0 costs observer 0 one grant in the first arm and two in the second. If charge comprises the stable outlet reading and the sum of local stock-and-door contributions, a common start cancels, and only these nine final differences can contribute. An independent electrical bound on their total absolute contribution below half a common unit would exclude the unit-versus-half assignment here. This reduction allows different calibrations at different workers. A meter sensitive to other retained records needs its own bound. [Finite implication](Balance.lean)

Four of the nine local electric contrasts suffice if charge is additive in stock and ready doors with stable outlet gains. Two independent four-worker formulas predict the same source difference. Separately, the fourth probe that 35 funds after the deposit has left brings back a date that identifies the prior source. A compensating grant can hide its order from 35 until a second observer reports. [Four-worker comparison](local_calibration/README.md) · [Paid return and local clock records](return_dates/README.md)

A direct experiment at three workers can now perform the local door settings in the four-worker calibration. Two native changes of collector placement also test whether the original comparison travels between installations. Every registered contact can be tested with three working payees, and four homes predict the held home-0 lane difference. [Three paid local turns](local_calibration/turns/README.md) · [Returning payment from a former collector](working_return/README.md) · [Cross-placement test](portable_charge/README.md)

## Six grants amplify the difference between two charge assignments

Give six consecutive grants at 0 from the original opening, clearing between them. The first three exit through **34, 32, 36**. The next three exit through **35, 33, 37**. On the same continuing bank we independently purchased all 38 three-door price lists before, between and after those two groups. Here is the sum of the costs of paying a specified local door once at every worker.

| Paid task | Before | After three | After six |
|---|---:|---:|---:|
| Pay door 0 at every worker | 65 | 90 | 77 |
| Pay door 1 at every worker | 88 | 65 | 82 |
| Pay door 2 at every worker | 75 | 73 | 69 |

Let each outlet have its own stable signed gain. Write $e,o$ for the mean gains over the three even and three odd outlets, in units per single exit. The previously measured 162-grant cycles restore all doors. Their six counts fix the per-grant readings through $27q_0=14e+13o$ and $27q_1=13e+14o$. Suppose source admission, the working bank and the exit account for all the conserved response. For $d=q_0-q_1$, the two three-grant **changes in the working bank** must be

$$ B_3-B_0=3q_0-3e=-39d, \qquad B_6-B_3=3q_0-3o=42d. $$

The difference of those changes is **$81d$**. Equal source charges predict zero. Values 1 and ½ predict **40½** in the same grant-normalized charge units. An independently calibrated electric reading of that difference, with an error interval excluding 40½, would reject the latter assignment for *every* choice of the six stable signed gains. Bounds on each cut propagate as $\epsilon_6+2\epsilon_3+\epsilon_0$. This use of the full cycles assumes no unpriced change in the working-bank reading on those restored cuts. [Cycle counts and normalization](../README.md#what-the-six-outlets-can-establish) · [Checked coefficients](Balance.lean)

The table is an immediate check on the simplest candidate instruments. Any single task column with one fixed nonzero gain would have to satisfy $14(B_3-B_0)+13(B_6-B_3)=0$. For the raw grant costs the three left sides are 181, −101 and −80. An arbitrary zero offset cancels and rescaling cannot restore the identity. Other ways of combining the tasks remain possible.

**A control that survives conservation at every payment.** Give even outlets value 15/2 and odd outlets −6. Give each worker a stock coefficient equal to the mean of its three payees' values. On payment, add the payer's coefficient minus the payee's value to that payer's door offset. The three increments sum to zero on a full turn. The resulting meter conserves its reading on every one of **39,690** recorded payments across four programs. The reader joins 38,556 bilateral working transfers and checks 1,134 collector exits at their payers. For one grant at source 0 the total door offset moves by −6½ or +7. At source 1 it moves by −7 or +6½. It cancels over each entire program. A pooled unit per grant also conserves on every payment. This is an explicit reason why measuring conservation alone leaves the electrical interpretation undecided. [Per-payment reconstruction](check.py)

OW-01 still requires identifying the electric response in a common electron unit on independently isolatable products. OW-12 also requires identified fractional constituents whose readings compose in a confined preparation. The two sources here are funded preparations. An independent charge-sensitive coupling to the nine differing stations, or to the same two separately addressable captures at Level 202, would supply information the price histograms omit. [Independent operation of the two captures](../central/addressed_pair/README.md)

Run `python3 -IBS read.py` for the receipt audit, `python3 -IBS check.py` for all four cycles, and `python -IB acquire.py` in the reference environment to reproduce the ten marked releases and their 418 local price panels. The formal argument checks with `lake env lean /absolute/path/to/Balance.lean` from the repository's Lean directory.
