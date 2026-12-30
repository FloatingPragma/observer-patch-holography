# Two outer catchers predict a local packet reading · OW-01

**Two neighbouring sources predict how all 770 launches from observer 32674305 end.** The twelve catchers record the predicted counts, including **148 apiece** at 32674307 and 32674309. The same two catchers could settle an ambiguity about the signed packet when it returns to 33360896. Their ordinary counts are measured. Identifying the electrical response to one arrival at each is the remaining calibration. [Source and catcher books](../../../../../books.json.gz) · [Packet and work bids](../../books.json.gz) · [Collider replay](replay.json)

## 2a and 2b · Predict the individual catcher totals

Six ring stations have a forwarding neighbour each, with two outer catchers behind each forwarder. On each calibration launch the single extra grant travels freely until a catcher receives it. Residents are restored for the next launch and the working doors carry forward. All twelve workers return to their original ready doors after 770 launches at a given source. Take any ring source Y and its two ring neighbours X and Z. For a catcher $c$, let $N(Y,c)$ be its receipts from the entire Y calibration. If $c$ is one of Y's two outer catchers write $I_c=1$, otherwise zero. Each working station pays all three doors equally often over a restored cycle. The corresponding harmonic accounting at Y and its forwarder predicts

$$
8N(Y,c)=3[N(X,c)+N(Z,c)]+770 I_c .
$$

The reader reconstructs every delivered path and checks this identity for all six choices of Y and all twelve catchers. Withhold the row for Y = 32674305 and use only those for X = 33360896 and Z = 32676864. The resulting **(36, 36, 27, 27, 36, 36, 69, 69, 148, 148, 69, 69)** matches Y's recorded row in the original catcher order. This is a retrospective holdout on an existing archive. It needs no signed weights, repeat acquisitions or assumed electrical scale. [Raw calibration reader](../../../../../read.py)

## The same positive packet, priced on its return

Read the existing unpulsed release from 33358336. The packet passes through 33363969 into X, pays Y, and returns to X. X and Y date those three cuts at local credits **(1,0), (1,1), (2,1)**. Separate work purchases and first-door challenges assay 24 stations against the bypass. At the final cut the sole extra job is back at X, while both X and Y have the negative remainder on the calibrated three-valued meter. [Flight, dates and remainder](../README.md)

Give each outer catcher a fixed signed gain per receipt. The mean terminal reading per grant sets each worker's stock gain. A payment to $v$ moves $h_v$ of this inventory to it. A change of the payer's ready door accounts for the rest. We examine integer gains in a unit where every site's stock and every door increment must reproduce the measured remainder modulo three. Choose the three signed input references $(h_1,h_3,h_5)=(-1,+1,-1)$ for the negative, positive and negative stocks in ring order. These exact real values are **supplied**. The native preparation gives the three remainders. X is ring station 3, Y station 4 and Z station 5.

Here are all such terminal calibrations. Assign any ring integers $h_i$ with their native residues $(0,-1,0,+1,0,-1)$ modulo three. The gain at forwarder $i$ must be $f_i=3h_i-h_{i-1}-h_{i+1}$, with ring indices cyclic. Its two terminal gains must sum to $3f_i-h_i$. Pick the first terminal gain in its specified residue class and the sum fixes the other. These conditions are sufficient because the recorded residue closes every three-door turn, and the measured terminal response gives these harmonic gains uniquely. This freedom is present on one fixed apparatus. Relabelling its terminals or transporting them from a different source would require a separate calibration.

In particular $h_Y=3k$ for some integer $k$. At the three recorded cuts the signed readings at (X,Y) are $(1,0)$, $(1-3k,3k)$ and $(2-3k,3k-1)$. The incoming return from Y always delivers $h_X=+1$ on this normalized meter. A current of −2 on that very return, while retaining the first +1 reading, would require a history-sensitive account outside this class. A −1 **final total at X** is possible under a static meter. It follows from +3 going out to Y first.

| $k$ | Gains per arrival at Y's two outer catchers, example | Final (X,Y) | Signed total over Y's 770 launches |
|---:|---:|---:|---:|
| −1 | −12, −12 | +5, −4 | −2,310 |
| 0 | 0, 0 | +2, −1 | 0 |
| +1 | +12, +12 | −1, +2 | +2,310 |

All three explicit banks agree on the other five source totals. The checker uses all 4,620 paid calibrations, all 24 stock residues, 36 working-door offsets, and all three dated cuts on the positive and both negative flights. Across the entire apparatus the smallest possible peak terminal magnitude under the three references is five. If all terminal magnitudes were at most four, the two ring gains on either side of the positive station would each have to be zero by the sum test below. The two outer terminals of the positive station would then have to sum to eight. This forces both to be four, conflicting with their actual residues 2 and 0. The $k=0$ bank attains five. [Explicit banks and checks](read.py)

## A two-catcher electrical test

Let $L,R$ be the gains per arrival at 32674307 and 32674309. Eliminate the forwarding gain from the two turn equations. Then $L+R+3(h_X+h_Z)=8h_Y$. The two normalized neighbouring references cancel, giving **$L+R=24k$**. If both absolute gains are strictly below 12, only $k=0$ is possible and X ends at +2. The examples at exactly 12 in the table show why a strict bound matters. Equivalently, an upper bound below 24 on the absolute sum suffices even with individually large opposite readings. [Finite theorem](BankTest.lean)

Use one independently identified electrical probe and one reference unit on matched copies of the two outer arrivals. Include its zero, signed gain, retained apparatus response and any uncollected outcomes. If the neighbouring references also need measurement, form $D=L+R+3(h_X+h_Z)$. With absolute reading errors $e_L,e_R,e_X,e_Z$, its total error is bounded by $E=e_L+e_R+3(e_X+e_Z)$. A measured interval $[D_{\rm obs}-E,D_{\rm obs}+E]$ containing exactly one multiple of 24 identifies $k$; an empty intersection rejects the proposed common calibration. The endpoint readings above also assume $h_X=+1$. No electrical gains or error bars have been measured here. Reweighting the existing receipts realizes a chosen meter and leaves the electrical identification open. A local integer calibration on this apparatus would still need to transfer to every independently isolatable product to establish OW-01.

Run `python3 -IBS read.py` in this directory. From the repository's Lean workspace run `lake env lean /absolute/path/to/BankTest.lean`.

A [reciprocal purchase at both catchers](reciprocal/README.md) measures outgoing currents of opposite signs. Four nearby real gain standards would constrain the remaining integer.
