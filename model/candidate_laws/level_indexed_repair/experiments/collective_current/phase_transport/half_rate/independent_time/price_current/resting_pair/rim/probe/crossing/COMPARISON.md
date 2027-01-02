# U compares two choices with a payment to P

**2a · OW-03 and OW-30.** U hears P. If exactly one of C and S joins P, U will skip P when it issues payments from its next intake. If both or neither join, U will pay P. P can check that payment in its own book. This rule holds on all 628 continuations below. Once the preparation ends, no command chooses a sender or supplies more funds.

[First six releases](README.md) · [Two controlled choices](CHOICES.md) · [Six-grant plan](TRANSFER.md) · [Nine-grant and Y plan](Y.md) · [Acquisition and reader](transfer.py) · [Collider introduction](https://ldc.floatingpragma.ai/?view=openwave&experiment=silent-turn)

## What can the observers predict?

Use both [resting captures](../../../README.md) on opening 54, first bounded Level 202 placement, ordinary priority. At release add six or nine grants at one of the 30 rim sites. U (65180) counts its fifth, seventh or ninth receipt from P (65157). Take one further service. Admit the appointment if U paid S (65171) alone and both D (65178) and T (65174) have nothing spare and would next pay Z (65173). In each panel 30, 26 and 21 appointments qualify respectively. Retain all 13 exclusions in each archive.

As [before](TWO.md), give Z two grants. Independently replace either direct grant by one grant to D or T and one immediate payment from that worker to Z. Every spendable amount agrees across the four choices. The laboratory selects the choices and the stop.

Y (65163) checks whether its current stock and next door suffice to pay D at its next opportunity. Use that answer **before** either advance. Predict C will join P if D advanced or Y can reach D. Predict S will join P if T advanced. U first hears C and S on every copy. Here are the next two intakes.

| C with P | S with P | U's following intake | U then pays, in order | Gap to that intake |
|---|---|---|---|---|
| No | No | C, S | P, C | 1 interval |
| Yes | No | S | C | 1 interval |
| No | Yes | C | C | 1 interval |
| Yes | Yes | C, S, P | S, P, C | 2 intervals |

The forecasts concern the first two groups and whether U pays P at the third. The complete third group and elapsed time are retrospective checks.

| Records | Rule fixed before running | Both initial groups correct | Payment to P after third intake, yes or no |
|---|---|---:|---:|
| [Six grants](transfer.json.gz) | Use D and T alone | 304/308 | 304/308 |
| [Nine grants](nine.json.gz) | Include Y | 308/308 | 308/308 |
| [Extra unit at Y](extra.json.gz) | Include Y | 12/12 | 12/12 |

At six grants the original site 62094 passes 12/12 including the four settings already examined at P9. Other sites give 292/296. All four misses have the same cause. At 64842 P7 and 64890 P9, Y can pay 65252 **and** D. D receives a payment from Z too. Even without advancing, it can pay Z and then C. Advancing D still reaches C. This correction was selected on the six-grant data.

At nine grants Y predicts both old exceptions and a third at 64844 P9. The original rule would give 302/308. At 62094 with six grants, adding a single unit at Y at the stop forces this behaviour at all three appointments. U’s payment now depends on T alone. The original rule would give 6/12. The two funding panels each have just eight distinct earlier notebook tuples and four patterns of balances and ready doors across U, P, C, S, D, Y, T and Z. The extra-Y panel repeats one starting pattern. The 628 continuations share histories.

## What holds at fixed probabilities?

When Y cannot reach D, compare two equally weighted pairs of settings. One pair advances both or neither, the other advances D alone or T alone. C accompanies P on half of each pair. S also accompanies P on half. On the next intake U **always** pays P in the first pair and **never** in the second. The laboratory sets the weights. Two classical bits and the cyclic payment rule explain this reading, including U's ability to compare the earlier receipts itself. The experiment supplies no quantum probability law.

## Which interval passed?

Use the [six existing clock controls](../../../../portable/timing/README.md) without refitting. This assumes joint dating within a local intake, stable handling by worker and payer set and stable flight by directed link. The two gaps from the initial mark have direct returns through S then P. For the third use the [signed path comparison](../../relay/causal/README.md) on ordinary contacts. Exclude T, Z and Y. D enters only in the S-without-C case, where it received no intervention. In that case a return via C, D and C can be compared with the earlier P return.

On **165 continuations** U hears C, S and P together on the second intake. Its next intake is **two intervals** later. The other 463 take one. The reader separately reconstructs the next local entries from a neighbourhood five links deep. That calculation predicts the silent opportunity. The elapsed gap comes from the matched payments. This gives a check against counting intakes as equal time. A repeated rest frequency and independently ranged wavelength for one free excitation remain open.

Run `python3 -IBS transfer.py` here to verify the books. With NumPy and the reference engine run `python3 -IB transfer.py --replay six nine extra` to regenerate the three archives. The first stores full continuations. The other two store eight services covering the test and run all copies to clearance. U's payments to P are matched by directed ordinal.
