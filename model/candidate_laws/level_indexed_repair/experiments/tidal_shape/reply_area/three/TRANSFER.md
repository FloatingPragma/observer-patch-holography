# What can X tell Y in four bits?

**2a and 2b · OPH-15 and OW-26.** On the [same two placements](README.md), move the input to the other side. X and Y can now calibrate all six stations’ work responses from their own receipts without knowing the length of the inlet branch. The conditional entropy comparison **reverses** even though the work predictions transfer. X can identify which comparison Y should see by reading a short piece of its own journal.

[Prediction before moving the input](MOVE.md) · [Moved books](moved.json.gz) · [Prediction for fourteen further openings](PHASES.md) · [Control books](phase.json.gz)

## One message between observers

On Level 2 X is 38 and Y is 33. On bounded Level 202 X is 12 and Y is 5. The second input enters the twelve-station tree at 37 or 25 respectively (position 1). Each of those stations counts payments arriving from the new feeder. Y's comparison table counts its own last issue jointly with the three neighbouring last issues immediately before each entrance over a full 865-entrance circuit. The table determines the conditional entropy and contact frequencies. To score the answer we reconstruct those registered reports from the twelve journals.

The [dictionary](identify.py) uses the three-door rule, the apparatus contacts, the intake priority and all admissible circuits for a separated input at position 1. The labels are agreed in advance. No fitted clock rates enter it. Treat rotations of a local period as equivalent.

* Y has four possible cyclic words of 216 receipt and issue pairs. Each leaves **fourteen** possible tables. These four sets are disjoint.
* X has 56 possible cyclic words of 483 pairs. Every consecutive window of **156 pairs** identifies one Y table. At 155 there is a collision between different answers.
* Sort the fourteen tables within each set lexicographically by their lists of reports and counts. X reads pairs 501 through 656 and reports the identified table’s index, 0 through 13. Y uses pairs 151 through 366 to identify its own set and applies that index. Four bits suffice and three cannot distinguish fourteen answers given only that cyclic Y word.

This additional test followed inspection of the controls. It succeeds on the four moved records and all 56 control records. Each date is the observer's own receipt followed by its issue. The comparison is retrospective. We supply the codebook and disclosure of the index. No common start, message delivery time or physical time per receipt is inferred.

The exhaustive check partitions the 108,990 admissible configurations per placement into 126 short circuits. An independent check of Community’s proposal gives 81 possible X joint tables. Three allow two different Y answers each. One more bit splits them all, the parity of the number of consecutive entrance pairs on which Y last paid X both times. This test uses entrance marks. The 156-pair test uses X’s own ordering alone once the dictionary is fixed.

## Replacing the supplied branch response

Give the end of the moved feeder 900,000 extra units at opening. There are no later grants. Both levels and both priorities give 19,273 entrances with no overlap. The [local calculation](moved.py) sees only the two centres' books in the two drives and their immediate neighbour names. It uses the same rule for the held quarter as the [original calculation](LOCAL.md).

| Reader | Period in pairs | Turns | Receipts by neighbour in the original order | Pairs predicted in the held quarter |
|---|---:|---:|---|---:|
| X | 483 | 161 | 342, 69, 72 | 2,666 |
| Y | 216 | 72 | 27, 28, 161 | 1,178 on Level 2 and 1,179 on bounded 202 |

Every held pair agrees. For a passive arm of a finite three-door tree, $r=1/(3-\sum r_{\rm child})$ lies in $[1/3,1/2)$ by induction from the leaves. With one powered arm and a closed cycle, the three ratios sum to three. The powered ratio exceeds one. Taking the passive readings gives $r_1=1/3$, $r_2=3/7$, $r_6=27/72=3/8$, $r_8=7/18$. The inferred central ratios agree in both directions. The [six-station response](README.md#from-two-books-to-six-predictions) matches all 36 paid entries. Using either drive twice leaves one outer ratio missing.

A ratio $1/3$ identifies a leaf. A ratio $3/8$ requires children summing to $1/3$, hence exactly one leaf child. Thus the inlet lengths used before follow from the opposite measurements, conditional on the tree, a single input at a tip, clearance and complete turns. The two local patterns give entrance counts $N=8(1831)-3(846)=12110$ and $K=3(342)-161=865$. The registered journals separately verify both returns. This calibrates work and the indexing of payments. It does not determine how long either circuit takes.

## Why the entropy ranking reverses

| Entrance clock | X entropy in nats | Y entropy in nats | Greater |
|---|---:|---:|---|
| Original, either placement | 0.723195 | 0.723797 | Y |
| Moved, Level 2 | 0.718153 | 0.710008 | X |
| Moved, bounded 202 | 0.721006 | 0.706956 | X |

The [reader](phases.py) compares the exponentials of the total conditional entropies as exact rational numbers. In three of fourteen short phases per placement one nominally available Y choice never occurs for its neighbour triple. Such entries count as zero.

Each separated entrance at 1 advances the last issues by **6,958** entrances at 7 modulo 12,110. A way to find the candidate stride $s$ is to compare the turns of position 6 heard by Y. If both advances end at the same doors from the same start, their issue counts differ by complete turns at every worker. The difference of the two grant vectors is therefore $(3I-T)$ times an integer vector, for adjacency $T$. Applying the response matrix at 6 requires

$$1831s\equiv 27(12110/865)\pmod{12110}.$$

The coefficient is coprime to 12,110. Direct advancement verifies the resulting identity on **every** admissible last-door configuration of each placement. Since the greatest common divisor of 6,958 and 12,110 is 14, one short circuit samples one residue in fourteen. Repeating it cannot restore the long frequencies.

## Which weights are justified?

In the [fourteen fresh preparations](PHASES.md) vary the extra opening credit at position 7 from 0 to 13 while giving the last feeder station 100,000 extra units. From the original long comparison starting after 512 entrances, look up index

$$[6958(512+i)+j-512]\bmod 12110$$

for credit $j$ and offset $0\le i<865$. All **48,440 twelve-station reports** match across the two placements and priorities. Both traversal orders reproduce the books. These comparisons overlap and are deterministic. Each preparation has 2,142 entrances. On bounded 202 credits 7 through 13 have one early overlap each. The reader checks prefix payments at clearance, then every subsequent trip separately. All scored trips are clear. Within these fourteen phases alone, 144 consecutive X pairs always select the phase. A 143-pair fragment can fail.

Suppose the fourteen phases have unknown weights and each short cycle is read uniformly. For every neighbour triple subtract the count of the first available door from each other available count. Equal conditional frequencies at both centres require the weights to annihilate all these differences. The matrix of differences has **rank 13** over the rationals. Its columns sum to zero over the fourteen phases. Hence simultaneous saturation of the [contact bound](../four/turns/ENTROPY.md) forces the unique normalized weights $1/14$ on this family. Invariance under a single extra entrance at 7 also forces them. Matching both centres’ contact-pattern counts alone gives rank eight. None of the 3,432 equally weighted seven-phase subsets reproduces those counts.

Pool the reports before computing entropy. Equal phase weights recover the original comparison, including the [projected areas](SURFACE.md#which-comparison-transfers). The controls supply those weights. A single short history does not. The physical sampling rule, the transfer to proper area and the response to an independently weighed source remain open. No gravity grade changes.

## Replay

Run `python3 -IBS phases.py` from this directory with assertions enabled. To compare the saved journals with the native engine, use the repository environment and run `python3 -IB acquire.py`, `python3 -IB moved_acquire.py` and `python3 -IB phase_acquire.py`.
