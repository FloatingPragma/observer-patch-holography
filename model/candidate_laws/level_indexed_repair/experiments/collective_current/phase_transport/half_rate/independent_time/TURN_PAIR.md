# One local pulse sets the phase of a free response

**2a and 2b · OW-03 and OW-30.** Wait for receipt 9 or 12 at 65176. Pay two ordinary neighbours in succession, using only money already present. Release. Observer 65180 reads opposite phases, **0011** or **1100**. The two clock payers keep identical payment books between the two shots all the way to settlement. The phase predicts what a real job will cost at the launcher one mark later.

The saving at the first mark is used up at the second. The detector resolves an alternating capacity to pay. It gives no independent rest energy.

[Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=turn-pair) · [Reader and native acquisition](turn_pair.py) · [First trigger](turn_pair.json.gz) · [Corrected trigger](turn_later.json.gz) · [Second price](turn_both.json.gz) · [Shifted tests](turn_shift.json.gz)

## Run the experiment

Start each arm from **the same opening**, case 3 of the [six-stripe experiment](PASSIVE.md), counting from zero. Use no source labels. The laboratory supplies the preparation, the opportunity for two early issues and the choice of when to try. It makes no change to the rule for who receives the payment. After the last attempt, the original runs freely to settlement. Work measurements use separate copies.

| Role | Bounded Level 202 | Complete Level 5 |
|---|---:|---:|
| Buyer X | 65176 | 2036 |
| Relay H | 65165 | 1995 |
| Recipient V | 65166 | 1998 |
| Detector U | 65180 | 2034 |
| Clock payers P and S | 65157 and 65171 | 2045 and 1941 |
| Companion C | 65183 | 2039 |

1. At the end of the intake reaching the buyer's chosen receipt number, give X and then H one opportunity each to pay. On the two successful settings the signed entries are X → H and H → V. No grant is added. There is no timing instruction at U.
2. At U interleave payments from P and S, counting each from one. Write **1** if C paid in the same intake and **0** otherwise. The four marks in the table are $P_5,S_5,P_6,S_6$.
3. At the end of each of those intakes stop a fresh copy. Let X buy twelve ordinary jobs. Count one grant after each refusal and retry. All jobs have matched entries. One additional grant before the attempt always lowers the bill by one with every purchased entry unchanged.

| Attempt on X's receipt | U's four answers | X’s four bills | Total |
|---|---|---|---:|
| None | 1010 | 10, 11, 10, 11 | 42 |
| 9 | 0011 | 9, 12, 10, 11 | 42 |
| 12 | 1100 | 10, 11, 9, 12 | 42 |
| 9 and 12 | 0101 | 9, 12, 9, 12 | 42 |

Every row holds on the two Level 202 mountings and the complete Level 5 sphere with both intake priorities. The clock comparison concerns the entire unmarked incoming and outgoing words of P and S on the two **single** launches, with the same opening. The detector can still distinguish those launches. In particular any common weighting of the two trigger dates leaves the clock payers' word distributions unchanged. The two phase words at U each have two ones per four marks. At a known mark the result is deterministic. The test does not derive quantum preparation probabilities.

## What one reading predicts

Write $s_k=10-\mathrm{price}(P_k)$ for the saving by X against the blank. At every tested pair,

$$
s_k=1-b(P_k),\qquad \mathrm{price}(S_k)=11+s_k,\qquad s_{k+1}=b(S_k),
$$

where $b$ is U’s companion bit and the last equality applies when the next purchase is tested. For instance after the early launch U reads zero at $S_5$. X will save nothing at $P_6$. The late launch gives one and X saves a grant. The last equation is a forecast between books. It does not assert that U has time to deliver its answer to X before the next purchase.

At the buyer's first option the **first** job succeeds on both arms at $P_5$. The distinction is the third job. At $S_5$ the first job itself is refused on the early arm and succeeds on the late arm. This last comparison was predicted before those purchases. The subsequent measurement at P tested whether other samples offset that apparent work difference.

**Shift the pulse.** In a further panel use receipts 3, 6, the pairs (3,6) and (6,9), and the controls (3,9) and (6,12). For a single pulse at $3n$ the measured prefix at U ends with intake $S_n$ at the laboratory cut. U's first companion bit changed from blank is at $S_{n+1}$, two local marks later. The change skips $P_{n+1}$. This predicts where U reads the change in its own book. The laboratory alignment gives no independent flight time from X to U.

The same three equations hold on both panels. Each covers six instructions on the two Level 202 mountings from pair 5 through 9 and the complete Level 5 sphere on pairs 5 and 6, with both receiving priorities. There are **288 pairs of bills** in total. The last equation holds in **108 initial and 108 further comparisons**. The later tests are new purchases and free releases on the same design. They were chosen after inspecting the earlier records.

## Controls that matter

* **Wrong trigger.** The original prediction used X’s third or fourth receipt from H. It failed. Those intakes are one group too early. X pays C, H refuses and U keeps its blank response. Counting all receipts instead gives the corrected test above.
* **Only X pays.** The first leg at receipt 9 or 12 alone gives the blank rhythm and costs on the observed interval.
* **Try twice with a gap.** At (3,9) or (6,12) we expected the second attempt at X to fail. X actually pays C and H refuses. The answer agrees with the first pulse alone. An observer counting attempts would predict the wrong outcome.

## What the clock and energy comparisons establish

The [midpoint proof](MIDPOINT.md) applies again on these actual payments. None of the pulse issuers or V is among the seven sites used in that proof. Use its first comparison at primary ordinal $n+1$ for the first pulse at $3n$. Keep the other two ordinals as in the proof. The reader checks both intake orders, all matched routes and a positive assignment to the passage times. Equal spacing follows within each of these releases if a repeated directed passage takes a fixed duration and priority reversal identifies simultaneous arrivals. No time unit is transferred between runs by assumption of a global clock.

On the bounded patches the single launches keep the four-mark response throughout the comparison from $P_5$ to $S_9$. Both consecutive pulses give a two-mark response. Sampling admits frequency aliases and these finite trains end. The Level 5 comparison stops at $S_6$. At equal mark spacing the sampled frequencies have ratio two. The savings at $P_5$ and $P_6$ alone total one grant on each single arm and two on the paired arm. **Taking the corresponding S prices as well leaves zero excess on every arm.** These are sums of prices on separate copies, not a purchase cycle extracting net work.

This resolves a preparation question about the [price oscillation](CLOCK_BILLS.md). One local operation sets either phase, the response starts with no periodic drive, and another observer predicts actual work. To close OW-03 the oscillation must belong to the same independently weighed resting excitation and its rate must agree with that energy on a physical time and action scale. For OW-30 a two-mark response delay supplies neither a wavelength nor a mass shell.

Run `python3 -IBS turn_pair.py` here. With the simulator dependencies, `python3 -IB turn_pair.py --native` repeats all four acquisitions and compares their decompressed bytes.
