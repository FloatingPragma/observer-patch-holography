# When all three prices return, must the charge return too?

**Two stations recover their original three prices. A signed current that stays with the moving region must nevertheless change the sum at the two stations by −3 source units.** This prediction assumes zero admission at the three neutral controls and a signed amount fixed on each directed contact. It allows different amounts in opposite directions and arbitrary real values, including on payments to neutral stations. The return is local. Neighbours and earlier entries in the books can still tell the histories apart.

[Plan](PLAN.md) · [Guides](guides.json) · [Receipts and prices](books.json.gz) · [Neutral controls](controls.json.gz) · [Acquisition](acquire.py) · [Reader](read.py) · [Matched pairs](paired.py) · [Algebra in Lean](Return.lean)

## 2a · One admission, three returns

On the ordinary Level 202 chart put one resident at A (32676866) and one at each neighbour. Point the neighbours back at A. Admit one surplus at A. Its local word alternates issue and receipt three times, with each neighbour paying back once. Repeat separately at B (32676882). Start each station at any of its three doors. Count actual issues and receipts. On held copies, challenge all three doors and match each payment to its receipt. In order from the initial door the prices are

| Cut at the donor | First door | Second door | Third door |
|---|---:|---:|---:|
| After admission | 0 | 1 | 2 |
| First return | 2 | 0 | 1 |
| Second return | 1 | 2 | 0 |
| Third return | 0 | 1 | 2 |
| Third neighbour initially vacant, after issue 3 | 1 | 2 | 3 |

A fourth challenge resolves a clipped zero. The third return restores both holding and ready door. The next actual issue repeats the initial door. Removing the last neighbour's resident preserves the first five payments and stops the trial there. Both incoming priorities give these comparisons. The same checks pass at the four donors in the independent test below.

## 2b · Eleven exterior comparisons and two returns

Use the [four-contact survey](../../README.md). A named station falls outside it when the latest recipient is more than four working contacts away. In every selected flight the **measured ternary changes** stay inside at every cut through the designated receipt. Demand this of a proposed finer signed reading too. Its exterior balance E at each named station must then vanish. This is an extra requirement on the finer reading.

Write XY for the amount carried by X's payment to Y. Each balance adds admission and receipts and subtracts issues. Let R be the change *since admission* at a returning donor, excluding the grant. Use a common additive unit s with admission +s at A and B, −s at D (32676894). U, V and W are 32676889, 32676893 and 32676891. The last five [guides](guides.json) give the following comparisons.

| Exterior station | Paid contacts through the cut | Balance from its own book |
|---|---:|---|
| A | 13 | $E_A=s+R_A-UA$ |
| B | 13 | $E_B=s+R_B-VB$ |
| D | 13 | $E_D=-s-DW+UD-DV+VD-DU$ |
| U | 8 | $E_U=AU-UD+DU-UA$ |
| V | 8 | $E_V=BV-VD+DV-VB$ |

For example, A pays all three neighbours and gets two returns. Compared with its complete turn, the missing receipt is from U. This argument uses fixed transfers on directed contacts. Even an arbitrary local function of holding and ready door with only bilateral changes would have this property here. Every payer goes from two units to one and its chosen contact fixes both its old and new door.

For each of AU, BV and DW make [two releases on one opening](controls.json). Either grant at the donor or grant directly at the relay. After the first payment to the relay the next five payments match exactly. The relay then lies outside the survey. Subtract its two balances. If the relay's own admission is zero, the three differences are respectively AU, BV and DW. This tests the effect of these payments without assigning zero to every neutral contact.

Adding the rows with signs $+,+,-,-,-$, subtracting the two R and adding the three differences with signs $+,+,-$ leaves **exactly $3s$**. All directed amounts cancel. Hence

* With exact exterior localization and $s=1$, $R_A+R_B=-3$. One absolute change is at least 3/2. If every exterior balance is bounded by $\epsilon$, replace that lower bound by $(3-11\epsilon)/2$.
* With one tolerance on all thirteen comparisons, at least one magnitude reaches $3/13$. The contact matrix has rank twelve. Thus the bound is sharp for this finite set of real equations alone.
* A reading that returns whenever the local prices do must satisfy $3s=0$. This holds in **any abelian group**. The measured ternary reading attains order three. An odd unit at an electric half turn has order two and fails this return requirement.

## 2a · Which detector would tell the difference?

Compare each donor just after admission with itself at its third return. Assume the [independently qualified electric command](../../half_turn/README.md) gives a relative phase $z=\exp(i\pi R)$ in these units, with a balanced reference and full visibility. For exact localization the product $z_A z_B=-1$. The two bright fractions $(1+\operatorname{Re}z)/2$ sum to **one**. If the product has bright fraction at most $\delta$, the sum is within $\sqrt\delta$ of one by [the unit-vector inequality](Return.lean). Use the command on the donor, excluding any extra phase from the guides.

| Proposed signed account | Changes at A and B | Bright fractions |
|---|---|---|
| [Bounded integer transfers](../README.md) | −3 and 0, order undetermined | 0 and 1, same order |
| [Recipient-only transfers](../admission.py) | −3/2 each | 1/2 each |
| Response determined by restored prices | 0 each | 1 each |

The last line cannot also meet all the signed exterior requirements. One calibrated donor comparison with absolute error below 1/4 separates the first two forecasts. The price records alone establish neither electric phase nor the electron charge unit.

## 1 and 2b · Without a neutral standard

The first 23 guides and four further returns require only nonzero source admissions. Weight the 23 exterior balances by the signs in the file and the four returns at 33360944, 32674410, 32674382 and 32674326 by $+,-,-,+$. Each of the 47 directed amounts cancels. Six admissions contribute $-s$ each. Exact exterior localization again requires at least one absolute return of 3/2 for a real unit. The common bound is $6/27=2/9$, sharp on these 27 equations by rank 26. Both rank checks use rational elimination. The sole dependence in each panel uses every row, so deleting any one row permits all remaining balances on that panel to vanish.

Here a price-based group reading only requires $6s=0$, and order six is possible. Combine the ternary change with parity of the change in holding. In the one-surplus runs only the latest holder differs in holding. An admission of either sign is odd and each transfer is odd. The unique residue modulo six with that parity and the measured ternary value is +1, −1 or 3 for a positive, negative or neutral destination. This reading assigns **3** to a neutral admission. The three direct relay controls expose exactly that choice if neutral admissions are required to vanish. This finite counting result has no assumed link to the gauge quotient.

Run `python3 -IBS read.py` and `python3 -IBS paired.py` here. The first reads 28 flights, 18 returns and 18 vacancies per priority, the second adds three pairs selected after the first cancellation. Run `python3 -IB acquire.py` and `python3 -IB acquire.py --controls` with native dependencies to repeat both archives at widths four and seven. In the repository's Lean directory run `lake env lean /absolute/path/to/Return.lean`. The finite test permits history-dependent charge, extended support and transfers that depend on other records. No external clock, duration or particle mass enters it.
