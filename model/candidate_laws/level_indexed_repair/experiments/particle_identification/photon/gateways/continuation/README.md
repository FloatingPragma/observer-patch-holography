# Three incident directions can be recovered even when the flight stops

**2a · X identifies the input from two new tickets. Two stations immediately before Y can also identify it from the clock readings on their own payments to Y. Both answers survive removing the onward flight.** Y itself gets the same record for all three inputs at fixed arm and occupancy. The two reporting stations took part in the preparation.

Use the [silent prompt apparatus](../isolated_receiver/README.md) on the prepared Level 202 sphere. A selected neighbour pays X (32670726) and two vacant neighbours in one visit. Independently set X's next door to either arm. Repeat with the resident at X removed so the incoming unit fills the vacancy. Through clearance every such interrupted trial has **no issue at X and no receipt at Y** (32670751).

At W (32670746), the ordinary flight arrives from Y on credit 2, between the opener and closer. In the interrupted control the closer pays on credit 2. The subsequent probe itself causes a payment from Y on credit 3. The same payer appears in both histories. Counting it without W's shutter would turn the intervention into a flight detection.

[A separate page experiment](page/README.md) delivers a payer's clock to W on the original flight and tests a substitute with exactly the same report.

## Two positive comparisons

After clearance give 32670725 three grants and 32670721 two, together. On X's next two receipts keep the directed contact numbers on those two incoming links. They count from the opening, as in the [bilateral ticket definition](../../../../../engine.py#L301). The old payer need never be looked up. Next, on a fresh copy, add one grant at 32670723 to that assay. Compare the credit counts at which 32670744 and 32670748 first pay Y, each on its own clock.

| Input at X | Original neighbour | X's next two directed numbers | Two payers' local credits at issue to Y |
| --- | ---: | --- | --- |
| 0 | 32670723 | 1, 1 | 2, 1 |
| 1 | 32670725 | 2, 1 | 1, 2 |
| 7 | 32670721 | 1, 2 | 1, 1 |

The first comparison succeeds in all 12 [five-grant trials](books.json.gz). X's new incoming slots are identical. Only the link used by the burst has an extra earlier payment among the two links sampled. The first sampled number alone leaves two inputs tied. The second comparison gives both readings in nine of these trials. On the vacant second arm, 32670744 never pays Y. Adding the sixth grant as [predicted](PLAN.md#filling-one-missing-report) gives both readings in [all twelve](extra.json.gz). Some readings occur during the flight and some during the assay.

The two reporting payers are also spare payees of inputs 0 and 1 respectively. Each gets its first credit from the burst if selected as a vacancy. Otherwise it starts with the resident already present. This one-credit offset survives until it pays Y. The sender's absolute clock is available by separate comparison. Y's own receipt carries no such stamp.

## Which ordinary measurements are blind?

Fix the arm and occupancy. After the receive phase containing X's first credit, the selected payer has made a complete turn. Each of its two spare payees now holds the resident the other preparations already had. X has the same holding in all three trials. Both clock lines operated identically. The [native replay](trial.py) checks the complete payment conditions at this cut, including all ready doors, holdings, marks, service phase and neighbour priorities. It checks that both collars give the same records. Service phase is used in the proof only.

1. The [ordinary rule](../../../../../service.c#L79) selects the same issues and marks from those conditions. Processing those issues in the same receiving slots gives the same new compact words and restores equality of the conditions. Old ticket ordinals and credits do not drive ordinary payments. Induction includes every finite sequence of common admissible grants, even choices made from the new words with shared randomness. Require valid buffers and common operation of the apparatus.
2. Only ten stations could have different opening or burst histories, namely X, its three incident neighbours and their six spare payees. At every other station, counts, opening and old tickets agree as well. Its full ordinary journal therefore continues to agree, since the bilateral number is reconstructed locally. This includes Y, W and both shutter lines. Restrict to the unmarked region with no extra device, exported source history or special reporting channel. Choices made from these exterior journals also preserve equality. A controller reading earlier records inside the ten stations need not.
3. Thus even pooling all these exterior journals and revealing the arm gives at most **one correct input in three** with uniform inputs. Every possible input gives the same observation. This applies to arbitrarily long ordinary returns into the launch area under the stated information restriction. The two examples above show exactly why *new tickets inside the area* and *new compact words* are different instruments.

An analyzer recovering three sharp orthogonal preparations on a disclosed lossless arm would distinguish them. These preparations and exterior operations cannot realize that calibration. The result leaves other probes and an independently demonstrated mode open. Testing the [forward prediction](../BLIND.md) requires a response to the input on a known arm first. The count of available doors alone supplies no photon polarization.

Run `python3 -IBS check.py` for the independent clock and bilateral comparisons. Run `python3 -IB trial.py` for both native acquisitions at widths three and six.
