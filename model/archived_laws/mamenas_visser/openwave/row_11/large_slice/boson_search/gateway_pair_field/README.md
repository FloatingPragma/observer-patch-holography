# Field work with a gateway-pair action

The step-11 pickup gains **2.21348 × 10⁻⁶ model energy units** under a supplied action whose coupled terms involve at most two adjacent owners. The source debits **0.5 model energy units**. Splitting the paired terms into separate local curls preserves each owner's diagonal field action and yields exactly zero pickup work. Pairing only the marked source–pickup gateway suffices. [Comparison design](DESIGN.md) · [Observer receipt](receipt.json)

## Preserve the recorded carrier and reader

Use source row 7,961,447 port 10 and pickup row 7,961,450 port 8. The replay checks 29,760 original comparison bits and 2,880 detector bits and retains the same 320 held postings. The separate field comparison uses the same recorded addresses, meter faces and half-unit source debit as the spanning-face benchmark. It uses a supplied field clock with step 1/4 and the cold field and pickup store. [Archive and benchmark](../cross_owner_field/README.md)

The six-owner induced carrier has exactly the six recorded ring gateways. Summing a closed face's signed boundary over each owner gives equal incoming and outgoing crossing coefficients. A simple closed face with a nonzero crossing therefore uses every gateway. Each owner has two gateway ports at internal distance two. The six gateways and six shortest internal paths require at least 18 seams, and the recorded shortest walk attains that bound. This is a bound on connected faces in the enrolled carrier. [Finite flow proof](GatewayPairField.lean)

## Compare two-owner terms with their split controls

At each gateway take the first triangular face incident to its booked port at each end, using lexical order on port triples. Let the oriented curls be $u$ and $v$. The paired action adds $(u+v)/\sqrt{2}$ to the local curl matrix. The split action adds $u/\sqrt{2}$ and $v/\sqrt{2}$ separately. Both keep the same on-owner terms. The paired action adds $(uv^\mathsf{T}+vu^\mathsf{T})/2$ between adjacent owners when the curls are written as columns in the field operator. Each curl has zero boundary. In the recurrence audit the gateway-seam coordinates stay zero throughout, including while the pickup receives work. [Finite pairing identity](GatewayPairField.lean)

The receiver records signed face flux **0.003000695** at step 11 and the separate cold pickup store records the corresponding gain. The work ledger balances the source and pickup stores against the staggered field energy. Reversing the source reverses the signed flux and preserves the gain. Vacuum and the parked pickup give zero store gain. Keeping the five other gateway pairs while splitting the marked pair gives zero step-11 flux and pickup work. [Meter work identity](../sourced_field_capture/FieldLoad.lean)

Let $s$ and $p$ be the unnormalized source and pickup face columns. The exact integer matrix moments $p^\mathsf{T}(2K)^j s$, with $K=C^\mathsf{T}C$ for curl matrix $C$, start $0,0,0,4$ on the paired action. The receipt uses the complete moments through the reading to reconstruct the booked flux, signed incident midpoint and store gain by rational arithmetic. The first pickup midpoint with work is at step 4. The first resolved integer-appointment signed flux is at step 5.

The comparison establishes cross-owner pickup support and work balance for this supplied, adjacent-owner field action on the recorded geometry. The native archive still needs an observer comparison sensitive to the inter-owner constitutive action and a shared calibration between material clocks and the pickup. [Finite light-signal hypotheses](../../../../../../../../Lean/Screen/LightSignalMaxwellComposition.lean)

From the research root, run

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.boson_search.gateway_pair_field
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/boson_search/gateway_pair_field/GatewayPairField.lean)
```
