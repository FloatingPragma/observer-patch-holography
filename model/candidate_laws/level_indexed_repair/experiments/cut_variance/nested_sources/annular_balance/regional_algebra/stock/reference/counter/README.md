# Observer 0 receives the number of compatible exterior histories

On bounded Level 202 opening 1525, two interior reporters send observer 0 enough information to recover the exterior completion count $d$ at cut 3. On its own receipt clock, 0 counts how often 5 pays it and how often 7 pays it between two receipts from 3. The same fixed lookup returned the correct $d$ for **all sixteen original preparations**. It uses the two counts alone.

| Original mask/donor | Marker credits at 0 | Receipts from 5 | Receipts from 7 | Exterior histories $d$ |
|---|---|---:|---:|---:|
| 0/0 | 1914 to 1918 | 2 | 1 | 3 |
| 1/0 | 1914 to 1919 | 2 | 2 | 1 |
| 2/3 | 1915 to 1920 | 3 | 1 | 2 |

Before interrogation each reporter saves the number of its own receipts since its original opening mark. Observer 5 makes one full paid turn plus one per saved receipt. Observer 18 does the same. Home 7 counts the new payments it actually receives from 18 and makes one full turn per payment. Each turn by 5 or 7 delivers one receipt to 0. The first and last paid turns at 3 delimit the reading. Neither 5 nor 18 receives a new query payment before it reports. The original source-window marks, service order and identical reporting budgets are supplied. Preparing the detector used the [full sixteen-history calibration](../../parity/fresh/README.md) before the [registered runs](PLAN.md). Nine trials have width 1, four have width 2 and three have width 3.

**What the controls lose.** On 0/0 and 1/0 suppressing only 7's forwarding gives the identical two payments from 5 between 0's credits 1914 and 1917. Their correct widths are 3 and 1. With the relay active, the last two rows in the table both take five ticks. Erasing who paid and retaining only that elapsed time merges widths 1 and 2. Retaining *both absolute marker credits* distinguishes different widths on this finite menu. [All readings and control collisions](readings.json)

For the donor and parity exposures with weights $(1+tσ)/16$, observer 0's measured mean of $\ln d$ has slopes $-\ln(27)/16$ and $\ln(4/3)/16$. They cancel the respective interior entropy slopes at the full counted reference. Reweighting was applied after each trial was decoded. The detector establishes a positive local report of this particular finite reference observable. Changing the counted menu changes what $d$ means; converting the report into area at fixed proper volume requires an independent geometric survey.

Run `python3 -ISB read.py` to check both ends of each reporting payment and the original completion counts. Run `python3 -IB acquire.py` with NumPy to regenerate both query windows from all sixteen cleared banks. [Native reporting books](books.json.gz)
