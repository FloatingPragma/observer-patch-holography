# One outer observer can read a signed electric profile

**2a · Observer 1104.** Repeat the [two registered tree experiments](../echo/README.md) with only the launching station's terminal answer. For a fixed signed profile, launch tag 5 among 4 and among 1 on different copies. After a chosen number of visits to its only enrolled contact, ask 1104 whether it holds 5. There is no intervention or detector at any other station during the inversion. The field, stock labels and order conventions are as in the [plan](PLAN.md). The chosen stock templates and the graph are supplied, and the signed levels are hidden from the reader.

[Reader](reader.py) · [Random draw](seed.json) · [Inputs](local.json) · [Sealed predictions](seal.json) · [Held counts](held.json) · [Results](result.json) · [Replay](test_boundary.py)

## Why every competitor can be checked

Measure distance in edges from the launching leaf. A return path visiting a vertex $r$ edges away requires at least $r$ additional visits by the [path timing proof](../echo/README.md). On visit one the tag can respond to its single active link even when it stays. More generally at visit $v$ only vertices of depth $<v$ can occur on a contributing round trip. A diagonal potential depends on the path to that vertex and a stay depends also on the active outgoing edge. Every other electric term is a common phase. Thus the complete marginal at visit $v$ depends only on edges whose **nearer** endpoint has depth below $v$.

Start with the empty assignment. Add all $9^k$ possibilities for the $k$ new edges in the next set, compare both frequencies and retain all compatible extensions. Apply that rule to both trees at each visit. By induction a discarded partial assignment has no compatible full extension. The largest batch was 1,458, while the full prior space contains $9^{16}$ assignments. The [forecast log](forecast.json) records visit, tree, new indices, expanded count and survivors after each contrast.

We use the [first-arrival sampling bounds](../echo/README.md) with an additional $10^{-10}$ guard. The 144-bit table checks each rounded entry to $10^{-15}$. In binary64 with rounding to nearest, each output involves at most two unit-modulus-bounded products, a sum and a phase. For input norm below two, bounding each real rounding by $2^{-49}$ for magnitudes up to eight gives an absolute component error below $10^{-13}$ per layer including the table. The exact layers preserve norm. Over at most 48 layers to visit eight this is below $2\times10^{-11}$ in norm and $5\times10^{-11}$ in probability. The independent matrix exponentials at the 608 sampled inputs agree within $4\times10^{-15}$.

## The seventh visit

At six visits the archive profile and the alternative interchanging the readings on links 1 and 2 both survive. The early tree has two leaf children of 1115 on these links. Exchanging their couplings and order preserves the root response by the [order identity](../calibration/single/README.md). On the late tree neither link can enter by visit six. The seventh visit first includes link 2. The two contrast gaps are $1.56918\times10^{-6}$ and $7.16389\times10^{-5}$. Thus the ambiguity has an experimental resolution.

All three development profiles and all 16 further profiles have unique solutions after seven visits. The reader was frozen before the new draw. The predictions were sealed before the held counts. Fresh launches from 1112 at contrast −4 and 1104 at equal charge give **1,920/1,920** held frequencies on the new profiles at visits nine and thirteen, across both trees and all homes. The development cases give another 360. Sign reversal misses all 1,140 charged cases. It leaves 1,140 colour cases invariant. Erasing phase at each layer misses all 2,280.

The matched solution reproduces the 32 endpoint charge changes in the primary catalogue. This comparison checks the physical meaning of a transplanted profile. The two oriented cycle sums in the reported bases are 6 and −5. No cyclic release is assumed. For exhaustive results on the **actual opening support**, use the [one-tree proof](../consensus/README.md).
