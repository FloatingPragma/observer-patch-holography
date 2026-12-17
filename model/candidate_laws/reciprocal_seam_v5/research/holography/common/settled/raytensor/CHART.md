# The fork fits the seven observer histories in two different ways

[Integer certificate](chart.py) · [Checks](test_chart.py) · [Original order and scalar register](../../join/README.md) · [Angular comparison](README.md)

**2b · Shared history.** All twelve initial records used by the fork and its helpers fit alongside the 86,538 events of the seven-observer chart. The extended order has **86,550 distinct events**. Keeping every recorded first-arrival threshold fixed, two placements give D to B separations of 3.744 and 20.347 in fitted units. A separate four-home check excludes direct identification of shortest contact count with geodesic distance.

## Registration and comparison

Use Level 202 v5 job 20261216-v5-r13952-02, seed 2026120202, shot 0. The [manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) has SHA-256
~~~text
e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a
~~~
The reader checks the [previous witness](../../join/proof.json), [consultation certificate](../../../diamonds/certificate.json), [central records](../../../receivers/central.json), journal digests and [111-home extract](../returns/sites.json). The consultation certificate, central records and extract share a join digest. The [six-home survey](../scopes/views.json) has the same six version vectors and receiver order. Both that survey and the [angular counts](receipt.json) identify the same manifest and extract. The replay uses the saved extract. See [the port registration](../ports/channel.py) for the fork labels.

Add 1600534000 to the suffixes of D,B,A,C,X,Z,U,T,H,Y,V,L in that order. The first eight are the pilot seats. H is the disclosure receiver. All twelve keys differ from one another and all nineteen prior keys. In particular the previous remote X was 1510014976. The fork's C and B differ from the correspondingly named distant observers.

| Home | D | B | A | C | X | Z | U | T | H | Y | V | L |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Suffix | 782 | 777 | 730 | 731 | 728 | 776 | 729 | 550 | 556 | 559 | 545 | 722 |
| Observer 0, $c$ | 3777 | 3776 | 3775 | 3774 | 3773 | 3774 | 3773 | 3772 | 3771 | 3770 | 3772 | 3773 |
| Receiver 1565594273, $b$ | 1023 | 1022 | 1021 | 1020 | 1021 | 1022 | 1019 | 1018 | 1017 | 1016 | 1016 | 1017 |

Decoding each [packed record](../../../receivers/assess.py) gives the seven versions $(c,c-1,c-1,c-1,b,b-1,b+1)$ and slots $(0,1,0,1,0,1,0)$. Each receiver first has the full fork roster when D arrives. The order comparison uses versions. Loads and slots remain attached labels.

## Exact order extension

Keep the seven productive chains through their recorded stops, their initial records included. Retain the twelve other prior initial records. Add just the twelve fork initial records. Under the [first-receipt rule](../../../diamonds/README.md) an origin whose first version at receiver $j$ is $n$ enters its consultation history exactly from $n$ onwards. The new homes are distinct initial events and therefore pairwise incomparable. Later pilot experiments are separate follow-ups.

Retain the [nineteen old positions and offsets](../../join/placement.py). With $a=c-3777$ and $d=b-1023$, assign each new event
$$
 (x,y,z,t)=(3266.90+.88a-.14d,\ 247.20+1.62a+2.05d,\ 0,\ 500).
$$
For the second placement change only D's $z$ to 20. The time coordinate labels a fit. Each receiver's own first mark still defines its local zero. For source $i$ and receiver $j$ let $L=n+t_j-t_i$. Integer squares verify
$$
 \max(0,L-1+m)<|\mathbf x_i-\mathbf x_j|<L-m .
$$
Use $m=.05$ for the 84 new windows and $9\times10^{-6}$ for the 126 old ones. All different home events are strictly spacelike with at least the latter margin. Thus no receiver can reach another initial record in reverse. The same windows hold for $\eta(t)=A(1-e^{-t/A})$ at $A\ge10^{14}$ because each mark shifts by less than $14000^2/A$. Both flat and expanding labels work.

The seven chains contribute 86,526 events. A chain with last version $N$ contributes $\binom{N+1}2$ strict within-chain pairs. A directed window contributes $\sum_{k=0}^{\min(N_i,N_j-n)}(N_j+1-n-k)$ pairs, with $N_i=0$ for home-only sources. The totals are 2,912,325,353 comparable and 833,082,622 incomparable unordered pairs. Shifting one withheld arrival by one fails the corresponding window in either fit.

**2a · Conditional field inclusion.** The [regular scalar register argument](../../join/README.md#exact-finite-register-in-a-regular-scalar-net) applies to the extended list. At the auxiliary cut $-10$, give each home one central cell and one private cell beyond the last excluding diamond of every other row. The two certificates check all 961 radius-$10^{-9}$ cells for disjointness, containment and separation with the conformal error allowance. Each tag has an odd 31 cells, sufficient for the anticommuting pair construction. The same parent radius 15000 works. This establishes the required finite geometry for the conditional register. It neither measures a scalar field at those addresses nor embeds the later shutter records.

## A tripod at the pilot itself

C has mutual contacts of ranks 31, 19 and 3 with A, X and U respectively. Each arm therefore costs one enrolled contact. The two journal rows above give an absolute first-version difference of two for A–X and A–U at observer 0 and for X–U at receiver 1565594273. By the [shortest-path bound](../../../../../openwave/world/RULER.md), even an outside shortcut must cost at least two contacts. The path via C realizes two in all three cases.

Under a common conversion to geodesic distance in a convex normal region, every pair of outer homes would have a minimizing geodesic through C. Each pair of outgoing unit tangents at C would then be opposite, impossible for three distinct arms. This excludes that exact distance calibration in a smooth spatial or static optical metric. It leaves routings, clocks and indirect reconstructions open. Identifying the angular ruler requires matching independent clock and length comparisons on the same later events.

From the repository root run

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor
.venv/bin/python -B -Werror -m "$m.chart"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_chart"
~~~

The certificate also runs directly with the standard library from this directory via `python3 -B chart.py`.
