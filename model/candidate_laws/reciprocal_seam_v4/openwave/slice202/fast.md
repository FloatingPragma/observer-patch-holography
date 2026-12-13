# Certifying the Level 202 ports on this cut

**One cap certifies every angular choice in the buffered patch.** The two endpoint holders can compare their original native addresses, reciprocal gateway slots and material port labels. Geometry does not select the labels carried on a release, and these checks alone are no evidence for an excitation.

[Proof calculation](fast.py) · [Graph compiler](fast.cpp) · [Small reference comparison](fast_test.py) · [Original per-owner verifier](../../../../../model/experiments/mamenas_visser_formation/lss202_geometry/topology.py)

## Domain and key convention

The core radius is 13,952 and the halo 96. The following proof applies only to the specified centre and radius at most 14,048. Use the same four-byte offsets as the earlier radius-7,904 core of release `20261203-electric-seams-v1` with manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The compiler rejects other centres and wider radii. On small tests the generic archive builder trims leading common bytes. Equality of **absolute** addresses is the comparison there. Keeping the same four-byte origin preserves the keys supplied to the seeded material calculation.

In units of 1/M, M = 2¹⁶, the reference planar grid inside the level-186 ancestor has integer barycentric corners. Recursively bisect its edges in the registered child order. The central observer's triangle has minimum barycentric component 7,037. Each small triangle has corners o + s eₖ in cyclic order for s equal to +1 or −1, with eₖ the barycentric unit vectors. Across the edge between vertices i,j its opposite corner o + s eₖ is replaced by o + s(eᵢ+eⱼ−eₖ). Orientation sign s changes. For s positive, crossing can decrease a minimum coordinate by one. For s negative no minimum decreases. Hence across 14,049 crossings, including the exterior neighbours used for angular scoring, any minimum decreases by at most 7,025. All corners remain strictly inside the shared ancestor. The compiled peer recursion independently rejects any crossing of its boundary.

## Rigorous angular enclosure

Let A,B,C be the actual unit corners of that ancestor. The original 1,152-bit outward interval checker verifies their distances to A are below D = 2⁻¹⁸⁰. Every normalized midpoint and centroid stays in the same spherical cap. Indeed any convex mean m in that construction satisfies A·m ≥ 1−D²/2 and ‖m‖ ≤ 1. Normalizing preserves the inequality and changes the vector by at most D²/2. Each midpoint stage therefore incurs at most its parents' maximum deviation from the affine construction plus D²/2. After sixteen stages and a centroid the error per centre is at most 17D²/2. Shared midpoints agree by symmetric addition and normalization. All children keep the orientation of the parent since the child corner determinant is a positive multiple of the parent's before and after normalizing its corners.

For the three ancestor vectors a,b,c in the cyclic order corresponding to edge i,j and opposite corner k, the affine difference of adjacent centres is

    s (a + b − 2c) / (3M).

Inflate each Cartesian component by 17D². This encloses the true difference for **every** descendant edge with those labels. The length has strictly positive lower endpoint. Enclose the tangent frame using the cap around A and the original frame-selection threshold. For an actual unit centre p and neighbour q the normalized difference has radial component −‖q−p‖/2. This identity supplies the signed radial interval without cancellation.

For each candidate material port compute the dot product of the interval direction with its vector **minus each competitor vector**. Subtracting first retains shared tangent components, essential when the radial sign alone separates two winners. The strict lower bounds certify three distinct row winners for either orientation. The rows are (2,8,0) and (1,10,3) before rotation. Their minimum margin has lower binary exponent −204. Every competing distinct-port triple changes at least one row and loses at least that margin. The calculation uses the finite curvature error throughout. No angular approximation is substituted for a choice.

A corner child d rotates the ordered labels by d. The middle child 3 reverses the sign and rotates by two because its successive midpoints are opposite corners 2,0,1. The low sixteen base-four digits therefore determine the parity of the middle-child count and the rotation Σ min(d,2) modulo three.

## Graph, checks and replay

The C++ compiler grows the graph using the original child-to-parent reciprocal recurrence. It checks the shell counts, visits identifiers in ascending order and writes the packed arrays. Python checks sorted keys, all port choices by a separate digit table, reciprocal links, outer omissions and paths of decreasing distance back to the unique centre. The production call additionally checks 128 evenly spaced holders against the original full angular and reciprocal calculations. It writes the usual arrays and digest in an uncompressed NPZ, with the new proof and source fingerprints. The legacy geometry extraction remains unchanged. The compatibility flag `--workers` is accepted. One compiler process performs this calculation.

On a local check of all 24,769 holders at radius 128, the original full geometry comparison returned identical absolute addresses, distances, neighbours, back slots and labelled ports. A radius-192 packet also passed the original geometry extractor with a 96-ring halo. The automated test repeats the exhaustive comparison at radius 16 and rejects a perturbed port rotation.

From the RER root, with the same registered protocol and centre as the [previous campaign](../../../reciprocal_seam/cloud/large_slice_campaign.py), run

    .venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.slice202.fast "$PROTOCOL" "$CENTER" 14048 L202.npz --compare-reference 128
    .venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/slice202/fast_test.py
