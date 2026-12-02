# Coherent repair on a two-seam wedge

Two observers can reverse their request arrival order and recover the same accepted seam and the same source phase. The buffered priority instrument keeps the signed contrast private through the commit. An early copy of lower-priority readiness erases the phase, as does a copy of the signed contrast. Moving a single blank-seam flight from before the repair epoch to after it changes the permanently recorded accepted seam with probability one. [Exact replay](repair_epoch.py) · [Outcome weights](repair_epoch_records.json)

## Requests and prepared stocks

Use port order $(0,1,10)$ and give seam $H=(0,1)$ priority over seam $L=(0,10)$. Both collars start blank. Complete one request per seam in fixed time slots after both request flags arrive, with flight parked in those slots. Record the arrival order separately. A slot tries its seam once, committing on absolute contrast two and leaving the complementary output unmodified. Retain the ordered pair of commit or quiet results. On a successful commit, the stored word still carries the coherent sign and coin. The public tape identifies the accepted edge. [Joined port and certified write](README.md)

The full local input sector has total load two and central charge $-6$. Three basis columns place the charged double at one port. Twelve more place two weak stocks, each with two internal levels, at distinct ports. The lower-priority slot follows the higher one in both arrival orders. Its readiness probe is quiet after a higher-priority write because both written endpoints have load one.

Let $P_H$ and $P_L$ be the absolute-contrast-two projectors at the blank edges, and let $V_H,V_L$ be the corresponding restricted writes. The executable obtains $V_e$ from the joined charged write and checks $V_e^*V_e=P_e$ across all 15 columns. The three complete public branches have maps

$$
V_H,\qquad V_L(1-P_H),\qquad (1-P_L)(1-P_H).
$$

Their output effects sum to the identity. These operators give the same service tape and post-write instrument for either arrival order at fixed service times, including arbitrary reference correlations on the declared input sector.

## The phase in the terminal address record

Start a charged double at port 0 or at port 1. A native $\pi/2$ contact on $H$ produces the relative phases $+i$ and $-i$, respectively, up to one overall phase. Both histories in either launch give one successful $H$ commit and a quiet $L$ slot. To audit that branch, retain the public tape, undo the write on the material, apply the same half contact, and compare terminal port loads. At $\kappa=8$ the contrast factor of the half contact is one.

| Source phase | Occupation $(2,0,0)$ | Occupation $(0,2,0)$ |
| --- | ---: | ---: |
| $+i$, private collar | 0 | 1 |
| $-i$, private collar | 1 | 0 |
| Either phase, early lower readiness copy | 1/2 | 1/2 |
| Either phase, signed contrast copy | 1/2 | 1/2 |

Verification uses both arrival orders for each phase and control. The early copy queries the absolute contrast at $L$ before the higher seam writes. It tags the two source positions by ready versus quiet. The signed-copy arm instead tags those positions by the sign retained at $H$. In either arm the two copy outcomes and two terminal double addresses give four joint outcomes of weight $1/4$. The receipt includes both slots, every third-address or weak-pair reading and all zero-weight branches. The phase test therefore closes the coherence comparison for the buffered epoch with a private collar and identifies two specific readouts that change its instrument.

## A flight whose order changes the accepted address

Start with a sharp double at port 0. Use one $\pi$ contact on $L$, a full endpoint swap on the blank collar. Deliver both requests and compare the following schedules at the same total flight exposure. The successful tape remains shared after flight. The marked seam stays out of the free contact.

| Position of the flight | Accepted seam | Terminal port loads |
| --- | --- | --- |
| Before the epoch | $(0,10)$ | $(1,0,1)$ |
| After the epoch | $(0,1)$ | $(0,1,1)$ |

In the first schedule the flight takes the double to port 10, which makes the higher seam quiet. In the second, the higher seam writes the pair before the flight takes its port-0 weak stock to port 10. The complete address and occupation laws have total variation distance one, including at either request arrival order. The buffered instrument consequently supplies agreement across arrivals for the declared epoch. Interleaving a free flight across this commit changes its accepted address record.

From the RER root, regenerate the exact joint weights without sampling or compare them with the recorded file using the command below.

    python3 -B -m model.experiments.joined_seam.repair_epoch --check
