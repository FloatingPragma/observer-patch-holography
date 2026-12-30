# Two receivers distinguish seven optical preparations at one fixed setting

Left receiver 32676876 and right receiver 32676866 can identify seven preselected preparations from one pair of replies. Each receiver on its own reproduces the earlier calibration on six pooled source ensembles. Keeping both replies and the original source identities distinguishes a second account that fits those individual measurements. [Observer records](books.json.gz) · [Witness and controls](witness.py)

## What the two receivers read (2a, 2b)

Source 1940 commissions four local leaves. The same paid optical flight reaches X (32676889) after 5,167 or 5,169 payments according to its circulation. Both upstream analyzers are blank. On a copy of each caught preparation the same six-stage restored work purchase reproduces the archived bill. On the inquiry copy three laboratory grants fund one turn of X. Its first and third payments reach the two receivers, whose books were empty before the catch. The three taps retire these deposits before spending them. Each receiver retains its original resident and the marks it received. [Work standard and upstream calibration](../README.md)

Only then does the laboratory choose either a blank or one of six pairs at each receiver. Two independent leaves each receive one grant, deliver their selected single mark or a blank to the local junction, and the junction pays the receiver. The left junction's one resident is parked to prepare it for this purchase. Neither receiver’s door, marks or book is set by the experimenter. Each signs its first issue after its second receipt. The left payee is its question junction and the right payee is X. The two issues precede any onward purchase by either payee. All eight paid contacts of the joint inquiry have matching receipts. The physical cost is three burst grants and four question grants, separate from the work that the catch can replace. [Acquisition](acquire.py) · [Ticket decoder](read.py)

The recorded sign is positive for two marks, negative for four, and unresolved otherwise. The fixed settings are AB on the left and AC on the right.

| Actual source at 1940 | A | B | C | D | BCD | ACD | ABD | ABC |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Left | + | + | 0 | 0 | − | − | 0 | 0 |
| Right | + | 0 | + | 0 | − | 0 | − | 0 |

Here 0 is a recorded but unresolved reply. D and ABC coincide. Repeating the entire purchase on two collar widths gave the same local words in both circulation senses. Silencing either question leaves the other receiver’s full answer intact. Withhold X’s funding and both receivers answer from their question marks alone. When X’s resident is removed before funding the same burst, only the left receiver gets the preparation. [Prospective test](PLAN.md)

## What one transmitted qubit would permit

For seven equiprobable source choices, any sole unassisted qubit encoding and one fixed measurement identify the source with mean success at most **2/7**. For density matrices $\rho_i$ and guess effects $E_i$, each correct probability is at most $\mathrm{tr}(E_i)$ and those traces sum to two. This includes input-independent classical shared randomness. With arbitrary entanglement shared before the source choice, a qubit sent once raises the bound to **4/7**. Both bounds allow the receivers to pool their data. Here the first seven preparations give **7/7**. An optical encoding with other degrees of freedom or further source-dependent information crossing the boundary can carry the observed distinctions. Native payments carry the accumulated marks. [Bounds and control encodings](witness.py)

Pool the sources into the six original poles and independently alternate each analyzer with its complement, reversing its output convention on complementary runs. Each receiver resolves half the arrivals. All aligned resolved signs agree with the prepared pole. Both resolve on 48 of 192 distinct crossed source/setting purchases per circulation. Across the 36 overlapping crossed pole panels, that is four of 16 in every panel. Routing one qubit at random to one receiver and an erasure to the other reproduces the individual calibrations and predicts zero coincidences. A different control, one classical message bit with three fair signs shared in advance between the pole source and receivers, reproduces **all 54 pooled joint tables**, including coincidences. The seven-source comparison above keeps the source labels and excludes that information capacity under an independent source choice. [Exact enumeration](witness.py)

This constrains a proposed polarization-only description of the setup used for OW-29. Both receivers get paid records from an actively interrogated catch. The observed coincidences measure this funded interrogation. Transverse propagation at a calibrated speed and a freely advancing phase remain open. [Two-reflector echo calibration](ranging/README.md) · [Delayed question at the weighed catch](../retained/README.md) · [Earlier signed original at a fresh receiver](../originals/README.md)

Run `python3 -IBS read.py` for the independent check, or `python3 -IB acquire.py` with NumPy and the native compiler to regenerate all contacts on widths three and four of the prepared Level 202 collar.
