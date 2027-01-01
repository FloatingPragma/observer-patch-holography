# Can the phase signal pay for a different amount of work?

**2a and 2b · One controlled three-pair source, followed by ordinary service.** In the [example at M](../README.md#an-example-from-the-receiver), observer 32674306 reads minus in one order and plus in the other. Its last return leaves a deposit at 32674308. A single fresh grant there launches **28 payments in both cases**. Even their payloads agree. Withdrawing the deposit stops the job. One more fresh grant restores every payment.

The same apparatus can detect the phase change and resolve a one-grant difference. Changing the phase gives no such difference on this work standard. The measurement supplied the deposit. This experiment tests the value of the outgoing signal after detection.

## Two receivers, one release

Let the [detector](../layout.py) settle. The buyer has received three signs and paid twice. Follow the second payment back to a relay and then to a vacant outlet. The outlet takes its **first receipt** there. Its mask is the union of all three labels. All subsequent bids start at this cut on copies of the very same trial.

| Preparation | Buyer | Outlet | Payee on its first issue | Last payee with one fresh grant |
|---|---:|---:|---:|---|
| Complete Level 4 | 1028 | 1024 | 1 | 1 after 1 payment |
| Both Level 202 collars, second pair asked for its first member | 32674306 | 32674308 | 33360899 | 33360924 after 28 payments |
| Both Level 202 collars, second pair asked for its second member | 32674306 | 32674308 | 33360899 | 33363975 after 29 payments |

The task is the outlet's first payment through its next door. Charge the fresh grants needed there and let ordinary service run until quiet. Match each issue to its receipt by the physical contacts and their order. No dates from the service loop enter. The last payee and the number of transfers are additional predictions. They depend on the question asked of pair two. Neither count is an elapsed time or an energy.

* **Spend.** The original deposit and one fresh grant start the payment. With no grant the settled apparatus is silent.
* **Withdraw.** Park just that deposit with the collector before offering the same grant. No payment occurs.
* **Replace.** With the deposit parked, two fresh grants start the whole original continuation. Every new local entry agrees with the spend trial.

The least prices on this task are one and two. All other stations begin with at most one unit and nobody can pay until the outlet has two. These three trials test the threshold directly. The replacement and spend branches finish with the same working holdings and doors. The collector has the withheld unit on the replacement branch. No restoration of the earlier detector history is claimed.

## A second check from the payload

At setting Z the outlet receives mask 3 precisely when all three signs are positive. Each orientation with a given sign product has equal weight in the [enrollment](../device.py). Consequently the probability of mask 3 is one quarter of the probability of positive Z. Calibrate on the two Z poles, then use the buyer’s **other settings** L and R on copies to predict the outlet frequency. For signed product means the [trine relation](../PROOF.md#the-two-trines) gives z = −⟨L⟩−⟨R⟩. The forecast is (1+z)/8.

| Source | Mask 3 on the positive pole | Mask 3 on the negative pole |
|---|---:|---:|
| Z, calibration | 8/32 | 0/32 |
| L, R, M or N, each | 2/32 | 6/32 |
| T | 10/64 | 6/64 |

These are exact counts from the [original buyer and outlet records](../books.json.gz), checked for both gate choices. This is an algebraic comparison across settings using existing records. The weights are supplied. At M the three masks necessarily include both kinds of starting label or a 7, so the union is always 7. The earlier buyer can distinguish what this outlet has lost.

## What the price rules out

For any fixed detector setting, every exterior sequence of doors and directions agrees across all 128 programs and gate choices on each mount. The [reader](read.py) also reconstructs the same final holdings and next doors at **all** working stations from the common opening, supplied grants and withdrawals, and measured entries. No unregistered station participates in the original experiment.

This proves a restriction on future tests. Use identical service and funding controls, possibly chosen from the exterior door histories, with the same starting service convention and sufficient record capacity. The [ordinary payment rule](../../../../../../../../../../../../../service.c) chooses issues and destinations from holdings and ready doors. The payload changes labels and records but cannot alter those choices. Induction over service and funding therefore gives matching future payment counts and doors for every such control. Any job and cost determined by these quantities has the same attainable prices across the two poles, even if the prices depend on location. A controller using payloads or private writing orders can choose different jobs. That is a different assay.

For a common Hamiltonian of the form $H=cI+\Delta Z/2$ with fixed spectator contribution, an independent mean-energy reading would have a Z pole difference $\Delta$. Its L, R, M and N differences would each be $-\Delta/2$, and T would give $\Delta/4$. In contrast, all those differences vanish for the tested work price. If that price were the entire energy with one fixed nonzero conversion and offset, the gap would vanish too. A zero gap cannot generate the measured quarter turn by evolution under this Hamiltonian. A nonzero gap and a measured duration would have to satisfy $\Delta\tau/h=\pm 1/4$ modulo one, with orientation fixed separately.

This excludes using the recovered grant savings **of this signal** as that gap. It leaves open the energy before detection, other interactions and a work meter sensitive to more than holdings and doors. The [resting capture calibration](../../../../../../../../../../../energy/rest_pair/README.md) measures a different task. The [energy requirements of autonomous predictors](../../../../../../../../../../../../collective_current/phase_transport/paired_clock/period_bounds/dispatch/rate_error/ENERGY.md) provide bounds conditional on clock assumptions.

## Checks

The [forecast](PLAN.md) names the exploratory trials. The [native follow-up](acquire.py) replays writers 10 and 14, both gate orders and all eight settings on three mounts. It matches the original books before bidding. All **96 three-arm comparisons** in [the new records](bids.json.gz) pass. The reader separately derives the paid continuation for all 3,072 original cases. Once one surplus exists, exactly one station can pay until it reaches the first vacancy. This fixes the route without any scheduling assumptions beyond ordinary service continuing to quiet.

Run `python3 -IBS read.py` in this directory for the exact audit. With the reference dependencies, `python3 -IB acquire.py` repeats the native acquisitions and compares the decompressed records. Two acquisitions agreed byte for byte.
