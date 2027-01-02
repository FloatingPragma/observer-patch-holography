# Two controlled changes, one free reply

**2a · OW-03/30.** U can tell which of two workers paid a third station. Two grants buy four preparations with the same final spendable counts. After preparation, no command tells U when or whom to pay. U can read both choices on one intake. One intake later its payment to P compares them.

[Initial observation](README.md) · [One-grant forecast](CONTROL.md) · [Two-grant forecast](TWO.md) · [Native continuations](control.json.gz) · [Reader and acquisition](control.py)

## The original miss

Take opening 54, 71 or 84 with both resting captures and six extra grants at 62094. Continue from U's payment to S just after its ninth receipt from P. Put one extra unit at D (65178) or T (65174). Ask the funded worker to pay once. Both pay Z (65173). In a stopped copy the two preparations give identical new replies on the two isolated groups. On a connected copy, the final C in CHHVYYDC pays X for D and refuses for T, as predicted.

Now leave an independent copy alone. U first hears C with S. When T paid, U next hears S with P as predicted. When D paid, the forecast was P alone. **C came with P on all three openings.** The forecast of the complete groups therefore passed 3/6. The question about S alone passed 6/6. The [later calculation](TWO.md), recorded before running the interventions, anticipated the extra C. Retain the original miss.

## A common price for four preparations

At the same appointment give Z two grants. For the first grant either fund Z directly or let D pay it. For the second either fund Z directly or let T pay it. Take the D option first if both pay. That leaves exactly two additional units at Z and the previous balance at every other station. The paid workers have advanced one door. Z retains the preceding receipts. The first U intake is C with S throughout.

| Who paid Z | C's last answer on a separate connected copy | U's second intake after release from the stop | U pays P after the third intake |
|---|---|---|---|
| Neither | Refusal | P | Yes |
| D | Pays X | C, P | No |
| T | Refusal | S, P | No |
| Both | Pays X | C, S, P | Yes |

The first two data columns were forecast correctly on all 12 releases. The last column was found by searching the replies. A [separate forecast](TRANSFER.md) tests it at other appointments.

**Clock check.** On all six original continuations and 18 interventions, U's intake 17 funds a payment to S that returns to U at intake 18. U pays P from 18 and the reply reaches U at 19. The [same six controls](../../../../portable/timing/README.md) date each gap to one interval using just the three ordinary books at U, S and P. This assumes a common date within each intake, stable handling by sender and payer set, and stable flight by directed link. No duration is assigned to the external preparation, and this check ends at intake 19. The later issue to P uses local order.

## What the swap did

On each of the six [original releases](README.md) ask X once immediately after CHHVYYDC. It refuses at 62094 and pays C at 65244. Repeating the entire eight offers instead ends in refusal in both cases. On the swapped order CHVHYYDC, the first test ends in refusal for both releases, but **V Y D on the same copy** still gives 65173 versus C as D's recipient. Repeating the swapped order instead ends in refusal versus C paying X. The swap postpones the distinction. It does not erase D’s record.

Run `python3 -IBS control.py` to check the archive or `python3 -IB control.py --replay` with the reference engine and NumPy to regenerate every intervention and same-copy test.
