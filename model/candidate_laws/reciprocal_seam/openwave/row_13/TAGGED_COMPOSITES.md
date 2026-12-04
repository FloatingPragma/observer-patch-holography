# Binding three quark charge tags on the Level 202 home

On matched replicas of home 48006002, three antisymmetric colour pairs give a total colour singlet. The two preparations have constituent charges $(+2/3,+2/3,-1/3)e$ and $(+2/3,-1/3,-1/3)e$. Their mean energies, 101 and 93.5 exchange units, lie below every independent breakup threshold on the same instrument. At every release exposure the probabilities that one observer holds the complete, internally connected occupation are at least $19/32$ and $23/32$. These are single-exposure probabilities on fresh preparations. [Exact readings and bounds](tagged-composites.json)

## What the home prepares

The archive supplies the booked transfer from donor 48006004 to home 48006002 and the facing stationary owner 48006007. The commissioned release uses the 30 internal seams of each owner and the two enrolled gateways between them. The 36-port geometry, incoming booking and electric calibration come from the row 12 separation instrument. The observer prepares additional stocks on fresh replicas. The charge tags use the antisymmetric two-colour preparation measured on the quark-channel instrument. Its two-colour weak singlet is the up-type tag used here. Adding one weak-lower stock gives the lower component of its weak doublet, the down-type tag. The measured charge and colour classes also contain heavier flavours. [Registered three-cell chamber](../row_12/colour_string_tests/separation-work.json) · [Quark-tag specification](../../particles/standard_model/QUARKS.md)

In the home's local numbering the ordered colour pairs $A,B,C$ occupy $(0,1),(5,9),(7,10)$. One weak-lower stock occupies port 11 beside $C$. The neutral assembly carries another at port 4 beside $B$. Each colour contributes $+e/3$ and each weak-lower stock contributes $-e$. All other ports are vacant. Write $[yz]=(|yz\rangle-|zy\rangle)/\sqrt{2}$ and associate the three cyclic pairs $[23],[31],[12]$ with indices $1,2,3$. Prepare the determinant of these three indices across $A,B,C$. Its 48 signed words have equal squared amplitudes. Both diagonal colour generators and all six off-diagonal matrix units annihilate the combined word. A weak label has zero colour. The native exchange carries the same current for all three colour indices, preserving this total singlet and the total electric charge during release. [Preparation and generator checks](tagged_composites.py)

## What the seam readers weigh

Each active seam compares the endpoint loads and the odd outcome of the whole-stock exchange $S^E$. This exchange also writes the signed charge current on the corresponding electric pointer. Applying it twice restores the labels and the pointer. The positive odd projector is $(I-S^E)/2$. The common generator on all active seams is

$$H=\sum_{ij}\left[8(n_i-n_j)^2+\tfrac12(I-S^E_{ij})\right].$$

All stocks in these preparations have load one. The vacant replica has energy zero. A sharp initial flux provides the reference for each link. A charged exchange writes its current relative to that reading. The native sharp-link calculation applies $2H$ to every signed source word, adding amplitudes for identical material and electric records. The mean is its overlap with the original word divided by two. Its squared norm divided by four gives the second moment. Release uses $\exp(-itH)$ with every chamber link active. This experiment supplies a fixed comparison generator. Interleaving magnetic face updates or the scheduler's strict repairs would require a separate conserved meter. [Native current write](../../electric.py) · [Vacancy-referenced exchange comparison](../../particles/COLOUR_BINDING.md)

| Bank on the 92 seams | $uud$ tags | $udd$ tags |
|---|---:|---:|
| Total charge in units of $e$ | 1 | 0 |
| Occupied–vacant seams | 11 | 10 |
| Source mean energy | 101 | $187/2$ |
| Source energy variance | $17/4$ | $9/2$ |
| Lower bound for every independent breakup | 120 | 128 |
| Lower bound for one whole tag separated from the other two | 152 | 144 |
| Lower bound for three independently prepared tags | 200 | 208 |
| Lower bound on energy weight strictly below every breakup | $1444/1461$ | $529/531$ |
| Lower bound on energy weight strictly above the lowest breakup floor | $1.6665\times10^{-8}$ | $8.3854\times10^{-12}$ |
| Lower bound on one connected occupation at one owner, every exposure | $19/32$ | $23/32$ |

A uniformly red six-colour input has the same charges, weak sites and occupied addresses. Its means are 95 and $175/2$. Both are six units below the corresponding singlet mean at the same occupancy. Each control mean lies below its arm’s breakup floor. The all-red preparation fails all three original pair-odd tests.

The two prepared spectral distributions also extend strictly above 120 and 128, respectively. On the finite 92-seam chamber, apply $P(H)=\prod_r(2H-r)$ to the same sharp-link source $\psi$. Use roots $(202,220)$ in the charged arm and $(187,200,215)$ in the neutral arm. Summing all paths ending in the same complete material and electric word gives 8,598 and 98,448 nonzero coefficients. The exact Rayleigh quotients on $P(H)\psi$ are $1739121/12913>120$ and $7181274835/54408626>128$. A polynomial of the measured operator cannot create spectral support where the original state has none.

For the positive probability bounds in the table, each positive seam term is bounded above by nine times the projector onto at least one occupied endpoint. In each occupation word at most $6n$ seams touch the $n$ stocks, since the maximum port degree is six. Summing these bounds gives $H\le M I$ with $M=54n$. Put $T=120$ or $128$ and normalize $\psi$. The expectation of $(H-T)P(H)^2$ is positive. Its contribution from energies at or below $T$ is nonpositive, while above $T$ its integrand is at most $(M-T)\prod_r\max(|2T-r|,|2M-r|)^2$. Dividing the positive expectation by this upper bound gives the stated lower probability, rounded down. These bounds concern the source energy distribution. Detecting fragmentation requires a separate occupancy readout. [Exact norms and rational probability bounds](tagged-composites.json)

## Breakup and persistence on a common scale

For $k$ occupied ports in one intact twelve-port cell, enumerate all $\binom{12}{k}$ subsets and count occupied–vacant internal edges. From $k=0$ to $8$ the minima $b_k$ are $0,5,8,9,10,11,10,11,10$. Splitting an occupation across any number of cells costs at least $\min_{k_1+\cdots+k_r=k}\sum_i b_{k_i}=b_k$ before counting intercell seams. The verifier retains the lower bound for each of the 14 proper integer partitions of seven and the 21 of eight. Each independent fragment of size $j$ gets its own intact vacancy-referenced chamber and costs at least $8b_j$, because every odd-exchange projector is positive. Across all proper partitions the smallest such thresholds are 120 and 128. They include the possibility of tearing apart a nominal quark tag. A zero-cost cut through internal cell seams would change the instrument. [All partitions and source moments](tagged-composites.json)

The same bounds apply to a sharp reading with occupations on two or more owners. Partition the stocks by owner and sum their respective internal boundaries. For a disconnected occupation at one owner, partition by its connected components. No bond joins two such components, so their boundary counts add. All other configurations cost at least $F=8b_n$, giving 88 and 80. Let $P$ denote the joint event that one owner holds all stocks and their occupied sites are internally connected. For any state in the number sector the operator inequality $H\ge F I+(T-F)(I-P)$ holds, where $T$ is the relevant 120 or 128 threshold. Since the release conserves the initial mean $\mu$, $\Pr(P)\ge (T-\mu)/(T-F)$ at every exposure. Separately, the one-sided variance bound places at least $(T-\mu)^2/[(T-\mu)^2+\mathrm{Var}(H)]$ of the source energy distribution strictly below $T$. A spectral filter accepting this interval therefore has nonzero acceptance on the same prepared charge and singlet sector. Both certificates follow from the seam readings and the occupied boundary counts.

The home also has an enrolled external gateway from occupied port 0 to port 3 of owner 48006719. Opening it to a vacant cell raises both means by $17/2$ and both variances by $1/4$. Every other added link acts on two vacancies at preparation, so it leaves the first action of $H$ and hence both energy moments unchanged. For any finite extension by complete cells with the same unit-weight seams and vacant exterior, the subthreshold probabilities are at least $49/51$ and $2704/2723$. Complete connected occupation at one owner has probability at least $21/64$ and $13/24$ at every exposure. The bounds sum over all possible receiving owners. Destination-specific arrival and continuous monitoring require their own receiver records. [Authenticated exterior mouth](../row_12/winding-colour-custody.json)

## Can an observer recover a particular quark grouping?

On fresh copies, try each of the fifteen perfect matchings of the six colour sites and ask whether all three selected pairs are antisymmetric. In the total singlet sector the accepted subspace for each matching has rank one, the determinant of its three conjugate triplets. The squared overlap with its colour word therefore gives the joint probability. The preparation's matching passes with certainty. The six alternatives retaining exactly one original pair have probability zero. The eight alternatives sharing no original pair pass with probability $1/4$ apiece. Each probability belongs to its own detector setting on a fresh replica. Consequently a colour singlet, the correct global charge and co-occupancy alone cannot read back a unique grouping. The binding proof concerns the two commissioned charge-tag preparations. An assignment of physical nucleon spin, light flavour or rest mass requires additional measurements. [Fifteen pairing probabilities](tagged-composites.json)

From the OPH root, reproduce the exact results and the independent tensor and cut checks.

```sh
python -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_13.tagged_composites --verify
python -B -m unittest model.candidate_laws.reciprocal_seam.openwave.row_13.test_tagged_composites
```
