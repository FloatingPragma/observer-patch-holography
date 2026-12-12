# An open charge against a neutral clock

Observer 10 recovers **0.24999877 to 0.25000132** for one insertion above storage. Doubling that interval predicts **0.49999754 to 0.50000264**. Observers 10 and 154 together read **0.49999838 to 0.50000179** on independent counts. Against a separately prepared neutral excitation the pair has a beat consistent with zero. One insertion gives a negative beat. These are [seeded Ramsey simulations](frame_scale.py), with joint coverage above 99% under the stated trial model.

## One generator and two physical preparations

Use the [thirty vacancy arms](FRAME_ARMS.md) of `20261203-electric-seams-v1/level4`, seed 2026120113. Run manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`, journal SHA-256 `bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593`. The [source](frame_arms.py) verifies the original strict entrances. The experiment uses fresh replicas. Accept both collars and correct either recorded position. Prepare the [open exits](frame_escape.py) and start all thirty mobile regions empty. Stores 57 and 155 hold the first two lowers. The two exits are 9 and 179.

The apparatus supplies a balanced path bit. On alternative zero keep every lower stored. On alternative one bring a lower onto each selected guide. During the dwell enable all path and exit exchanges on **both** alternatives with unit gain and the same electric term. Keep the stores and supports parked. Use the same exposure on the neutral contacts described below. Charge remains inside each prepared block and all connecting links read zero. The blank contributes $4200/36$ on both alternatives. A common energy per material load cancels as well. The controlled operation prepares different words. It never switches a global energy phase.

Observe $n$ release comparisons on 10's continuing clock, matching counts with 154 and the neutral owners. At one exposure $h=1/3$ per comparison, the [opening calculation](frame_escape.py) gives a stationary word

$$
r=(1,0,-1,0,1,0,-1,0,1,0)/\sqrt5
$$

in path order followed by the exit. It has no exit amplitude at any time. The signed preparation uses this shape. Neither the pulse routing nor the decoder takes the line energy as input. Changes of gain, loading or launch can destroy stationarity.

## Preparing and recovering the complete word

Suspend free exchange during each control pulse. Apply one c4 step after each command or wait. Supply a reversible five-valued selector per active arm, with a real reflection taking its zero label to $(1,-1,1,-1,1)/\sqrt5$. With the selector value $j$ unread, use full swaps from storage to path site zero, then visit sites 1, 2, 1, 0 and proceed outwards to $2j$. Add the following waits on the first visits to 1 and 2. Pad before departure to 27 commands.

| $2j$ | 0 | 2 | 4 | 6 | 8 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Wait at 1 | 18 | 2 | 1 | 0 | 11 |
| Wait at 2 | 3 | 2 | 1 | 0 | 3 |

Clear the selector by subtracting $j$ modulo five if the lower is at $2j$. Use nine local interrogations and a round trip over eight links, 25 commands. These coherent controls, the common pulse timings and clean ancillary returns are supplied. Copying the intermediate address would change the experiment. The stored alternative waits through every command. With two active arms operate their disjoint controls in parallel.

The 53 commands including selector preparation give the same integrated excess of **$-951$ squared readings** on all five histories per activated arm. To recover, wait one field step and then reverse all commands, including the selector operations. Field time still runs forward. Reversing the path would drop its last electric contribution and add the initial zero. The leading wait restores exactly that last contribution. Thus both directions give the same phase $951/108$ per active arm. The [independent 55-dimensional check](test_frame_scale.py) propagates the selector, storage, exit and all nine path positions. It checks the outgoing column and the entire receiver row.

## An independent neutral comparison

Owners 1544, 3972 and 3975 hold two neutral uppers and a vacancy. Both connecting fields are zero. With only these two contacts activated in this trimer, the vacancy generator is half the three-site path Laplacian. The uniform word has energy zero. The normalized end difference has energy $1/2$. Prepare the uniform mode on alternative one. On alternative zero use either the uniform reference or the end difference. Two real rotations of adjacent vacancy modes suffice to prepare either from the last position. Supply these rotations before the charged controls and undo them after recovery, with equal timing. Every such exchange has zero electric write.

A separate neutral check activates just the last bond. Its transfer at one comparison has probability $\sin^2(h/2)$. The simulation gives 897 of 32,768 transfers. The full neutral beat with no charged insertion yields **0.33333267 to 0.33333381** neutral exposure units per comparison. Use this independently measured duration to convert all charged beats.

## What the observer counts

Check the whole word including stores, fields, selectors and neutral reference after reversal. Read the path bit in either quadrature. For return amplitudes $a,b$ on alternatives zero and one and $s=1,-i$, the joint probabilities for closed and sign $\pm$ are $|a\pm sb|^2/4$. The reference returns with certainty. Other outcomes have probability $(1-|b|^2)/4$ per sign. Keep all four counts. An ideal single-line panel has no failures. The decoder refuses any observed failure, incompatible visibility or inconsistent phase doubling. A permanent external copy of the path bit erases the measured visibility and gives a refusal.

For each panel use 32,768 fresh preparations per quadrature at zero and the 19 doubled delays from one through $2^{18}$. Divide both signed differences by the full trial count. The complex result estimates $b\bar a$. Remove the observed zero-delay argument, including all preparation phases. The slope of the negative argument gives the signed frequency per comparison.

The first phase must be on the principal branch. The ten-state matrix has absolute row sums at most $13/6$ in neutral units. For up to two arms and the neutral reference, $(2\cdot13/6+1/2)h<\pi$ on the commissioned short exposure. This independent bound excludes aliases for the fitted settings. Without it the counts determine the frequency only modulo $2\pi$ per comparison. In particular the load-contrast control below has no such branch guarantee.

Allow 288 sample means. Assign $+1,-1,0$ to closed plus, closed minus and other respectively. Hoeffding's inequality gives simultaneous error $\epsilon=\sqrt{\log(576/0.0075)/(2\cdot32768)}$ for each auxiliary binary frequency and $2\epsilon$ for each signed mean. The complex radius is $2\sqrt2\epsilon$ and subtraction of the intercept costs at most $\delta=2\arcsin(2\sqrt2\epsilon)<0.075$ radians. Since $3\delta<\pi$, take the closest turn to twice the preceding reading. The last radius is $\delta/2^{18}$ per comparison. Divide intervals using both ends of the neutral calibration. For panels with zero observed failures, the additional simultaneous one-sided upper bound is $1-(0.0025/288)^{1/32768}<0.000356$ per setting. Exact nonleakage uses the eigenvector identity. Counts alone give finite uncertainty.

| Active arms against the neutral end difference | Recovered frequency |
| --- | ---: |
| One | $[-0.25000133,-0.24999878]$ |
| Two | $[-0.00000080,0.00000090]$ |

## Controls on separate copies

After 12 comparisons, first measure exit occupancy directly on one bank. On another, reverse the selected preparation and test its complete return. Activate the signal alternative on these banks. For the upper control swap the stored lower with the next protected upper before the comparison. The upper's mobile charge change is zero, with the altered storage field held in common. Use the same loading schedule.

| Setting | Exit probability | Return probability |
| --- | ---: | ---: |
| Signed lower | 0 | 1 |
| Double mobile gain | 0.026085 | 0.804066 |
| Add $8(n_i-n_j)^2$ per mobile contact | 0.000106 | 0.451034 |
| All five signs positive | 0.033209 | 0.251596 |
| Signed upper | 0.065215 | 0.539731 |

This upper control tests the lower's *same* shape. The [neutral calculation](frame_escape.py) also finds a distinct upper word with exact nonleakage at energy $1/2$. Silence at the exit alone cannot identify charge.

The table gives ideal probabilities. The simulation includes 32,768 trials for each entry, the neutral bond trial bank, the five frequency panels and the copied-path control, 8,224,768 trials in total. The charge result is a work difference on this support. The neutral beat and the pair comparison test its size and addition. The storage choice, carrier identity and a physical vacuum still matter for assigning a rest mass.

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.frame_scale
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_frame_scale.py
~~~
