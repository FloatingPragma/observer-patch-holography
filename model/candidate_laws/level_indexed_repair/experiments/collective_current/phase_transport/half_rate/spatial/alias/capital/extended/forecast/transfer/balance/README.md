# Weighing two signals and reading the next ten marks

**2a and 2b · OW-03 and OW-30.** Four observers can weigh the two inputs separately. They save exactly one grant for each funded supplier on the same joint task. The prices add even when the readings interfere. With only one supplier funded, its neighbour gives the same ten answers on all 1,024 trials. A [fourteen-dimensional quantum fit](CLOCK.md) to the separate prices and clock readings gives a further [six-mark prediction](LATER_PLAN.md).

[First forecast](PLAN.md) · [Purchases and free continuations](accounts.json.gz) · [Acquisition](acquire.py) · [Checker](read.py) · [Clock calibration](TIMING.md) · [Two delayed returns](DETOUR.md) · [Frequency bounds](BANDS.md) · [Two jobs on the same release](ten/README.md)

## What a second observer can buy

Start at the [earlier appointment](../README.md). At the central reader's first or last tested primary receipt, give one additional grant to neither supplier B, either one, or both. Continue ordinary service with no further commands. U is the reader who may get the companion payment earlier. V is a different worker who can measure the funding even if U's timing stays unchanged. V has no direct contact with either U.

| Mounting | First B, U, V | Second B, U, V |
|---|---|---|
| Bounded Level 202 | 65178, 65180, 65174 | 65158, 64128, 64130 |
| Complete Level 5 | 2032, 2034, 1942 | 2046, 2018, 2020 |

After their next two intakes, take a copy and pause ordinary service. Each U and V must complete **six payments counting from release**. Ask each in turn to finish its quota, adding one grant on refusal and retrying. Ask each for a seventh payment without help. Every seventh request fails. Every worker has paid twice through each door. Each recovers its starting door and has nothing spendable. Both ends of every purchased payment agree. No buyer can pay another buyer directly. Any shortfall must therefore be funded at that worker. This proves the minimum for the four quotas under these permissions.

Let $z$ indicate whether U received from its companion at the starting primary intake and $g$ whether this arm was funded. Count spendable balances above the one-unit reserve.

| Worker | Initially spendable | Next two intakes together | Grants to finish six |
|---|---:|---:|---:|
| U | $1+z$ | 3 | $2-z$ |
| V | 1 | $3+g$ | $2-g$ |

For example, when neither U starts with a companion payment, the two U bills total four. The two V bills total four, three or two with zero, one or two suppliers funded. V's own bill reveals the input. The purchase uses no knowledge of the grant, its location or the launch letters.

**Control.** Charge instead for three *further* payments each at U and V, ignoring jobs already completed. If U's companion would have been late, funding the supplier leaves U with one fewer spendable unit and V with one more. The price difference disappears. These follow from the recorded balances. The six-payment orders were actually purchased. The [matched currents](../current/README.md) show why treating the initial grant as one identifiable moving object would miss part of the response.

## What the prices predict and what they miss

We used all 64 triples of the four local launches, both scans, both levels and two appointments on each. This gives 512 starting points and 2,048 purchases. All prices passed, including the 1,536 purchases on the 48 additional triples. The scans are repeat checks. The prices agree for matched output through the four workers. The experiment does not restore the entire apparatus.

On a separate copy without any purchase, mark one when U hears its companion beside the clock payer and zero otherwise. The intervening payer and primary payer should alternate. A missing or unexpected payer group is a failed comparison. The [original forecast](PLAN.md) extended the first two bits by the unmodified recurrence. It gave only **2,432 of 4,096** complete ten-mark words. Of 40,960 individual marks, 7,040 failed, including 768 with wrong payer groups.

* **Neither funded.** The original recurrence passes all 1,024 words.
* **One funded.** Choose the arm with the lower V bill. Every selected reader reports **1010101010**. This rule was found after the first forecast. The comparison with no grant has zero contrast in 256 cases, contrast of least period two in 256 and period four in 512. One unit of work does not identify the frequency of the difference.
* **The other reader.** Funding the first arm never changes the second reader’s word. Funding the second changes 384 of the 512 first-reader words.
* **Both funded.** The first reader departs from the single-grant rhythm at mark 4, 6 or 8 in 64, 256 or 192 cases. [Two extra receipts must reach its companion together](crossing/README.md). The second reader keeps the rhythm. Adding the measured costs cannot predict the two responses by simple superposition.

A retrospective table takes two input bits per arm, U's initial companion bit and B's last intake size minus one, plus each arm's combined bill. Learn the 64 entries on the first bounded Level 202 appointment in scan zero. The table predicts both words on the other 1,792 copies, including the off-pattern marks. All its input combinations were seen in training.

## The remaining physical question

The measured work is the cost of a specified output. Its interpretation as a quantum mean is a premise of the clock fit. Even an accurate clock fit leaves open whether the rhythm is the phase of a freely propagating matter excitation with independently measured rest energy. A classical relay also gives these answers. No spatial momentum or direction-independent speed follows from the two response times.

Run `python3 -IBS read.py` here. In the native environment `python3 -IB acquire.py` compares the purchases and the six-mark follow-up byte for byte.
