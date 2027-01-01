# Which purchases measure the volume?

**2a and 2b · Level 2 and bounded Level 202.** Give one of D’s absorbing outlets to a new reader E. W’s book now shows 24 replies from D for 64 payments to D, up from 8 for 24. Independent purchases at all four readers give a larger work volume. On a separate copy, one grant at a time, **only the buyer at the far end gives the corresponding three-bond frequency** among the two buyers tested.

[Prediction and bound](PLAN.md) · [Native books](books.json.gz) · [Acquisition](acquire.py) · [Independent replay](read.py)

## What the buyers measured

On the six [four-reader placements](../four/README.md) use U–B–W–D in path order. Ground the former feeder and leave the marked outlets unchanged. These are new, separately funded openings. The apparatus supplies one resident at each active station. Give each one extra to prime its doors and let the purchases clear. On separate copies fund U,B,W,D in turn, with $m=55$ units on four readers or 144 on five. Each reader counts its own issues. Dividing by $3m$ gives one entry of the paid matrix $M$.

All 144 purchases restored every door. Removing one unit broke restoration in all 144 controls. On the three layouts, the [two volumes](https://github.com/FloatingPragma/observer-patch-holography/blob/cb91855f9b2c04e0b056ba65892561f7249b8060/model/candidate_laws/level_indexed_repair/openRSI/switch/GROUND.md) and the [labelled midpoint sections](../endpoints/README.md) agree with the prediction. The two volumes below are squared volumes of parallelepipeds. Divide each by 36 for the squared volume of its tetrahedron.

| Added contact | Ground O,U,B,W $\Delta$ | Readers U,B,W,D $S$ | $64 A_U^2$ | $64 A_W^2$ | $16 A_{OU}^2$ |
|---|---:|---:|---:|---:|---:|
| None | 3/55 | 6/55 | 9/55 | 8/55 | 11/55 |
| D to E | 1/18 | 17/144 | 1/6 | 7/48 | 29/144 |
| U to E | 1/16 | 17/144 | 1/6 | 1/6 | 11/48 |

O identifies absorbed payments for the work calculation. The triangular cuts isolate U or W. The quadrilateral groups O with U. Activating E changes both volumes from the original values. Switching E between ends preserves $S$ and reflects the reader geometry. It changes $\Delta$.

**Why complete turns suffice here.** The priming leaves no mutual last payments. A later receipt requires the payee to issue again before clearance. Thus on this path every last-door chain exits. Let $t=mL^{-1}e_j$ for the [balance matrix](PLAN.md). These are integer turns at the given doses. No reader can exceed its proposed $3t_i$ payments first, since all its neighbours together with the grant can so far have funded at most that many. If payments are left over at clearance, the unpaid suffixes must balance at each reader and contain no collector payment. Every unfinished reader’s last proposed door would therefore point to another unfinished reader. Those doors equal the primed last doors, contradicting exit of every chain.

## Which conversion stays fixed?

The [reciprocity comparison](https://github.com/FloatingPragma/observer-patch-holography/blob/cb91855f9b2c04e0b056ba65892561f7249b8060/model/candidate_laws/level_indexed_repair/openRSI/switch/RECIPROCITY.md) distinguishes the direct bond weight $g=-(M^{-1})_{WD}$ from the conversion $K$ between D’s pooled outlets and a selected outlet at another reader. The paid matrix gives $g=1$ throughout. Opening E at D changes the D diagonal of $M^{-1}$ from 3 to $8/3$. D receives one payment back for every three it sends to E. Its two outlets now absorb $1+2/3$ per turn on average. This predicts $K=(1+2/3)/2=5/6$. Opening E at U leaves $K=1$.

Check this on separate copies by paying one grant, clearing and repeating. Before each grant, follow the recorded last issues to an exit, stopping on entry to E as well. For each of U,B,W the number of traces to either D outlet divided by twice the reverse count to the selected exit gives exactly the predicted $K$ on every full tour.

## The source that fails the volume test

From the same primed doors, fund either U alone or D alone for $m$ single grants. The reader totals equal those of the corresponding single large purchase. A bond is present when either end last paid the other. Count how often UB, BW and WD occur together.

* Without E both buyers visit all 55 patterns. The three bonds occur six times.
* With E the far buyer visits all 144 patterns. The bonds occur 17 times. The closer buyer visits 48 patterns three times each. The bonds occur 15 times on ten records and 18 on fourteen.

**The measured match forces a full tour on this apparatus.** The cleared next purchase from a fixed buyer depends only on the last doors. Once they return after 144 grants, the least period divides 144. A match to $17/144$ forces period 144 by coprimality. There are exactly 144 allowed door patterns on this path. Excluding mutual last payments gives $3^5-4·3^3+3·3=144$. The same argument uses $6/55$ without E. This selects the uniform last-door frequencies conditional on the independent volume test. No entropy maximum is presumed.

On those full tours the frequencies of joint selected exits and bonds also recover every other column in the table. For an entropy comparison, the last-door counts at U and W, ordered by B, spare and selected exit, are respectively (13,21,21) and (15,16,24) without E. With E at D they become (34,55,55) and (40,40,64). With E at U both are (39,42,63). These endpoint counts and W’s reply rate are further readings of the registered runs.

The [passive extension bound](PLAN.md) rules out retaining either original work volume by opening more answering contacts at these outlets. It leaves other preparations and proper area at fixed proper volume open. Purchases count work on each local book. Neither a proper time nor a gravitational effect on motion or light is established.

Run `python3 -IBS read.py`. With NumPy and a C compiler, `python3 -IB acquire.py` reproduces the archive. Both inlet priorities and both service traversals were checked. Matched copies and repeating tours are dependent.
