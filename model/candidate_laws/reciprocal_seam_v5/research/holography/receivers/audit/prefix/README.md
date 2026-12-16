# Independent opening-load and cut check

**2a · What can be read.** [The v5 worker bundle](../../../../../cloud/pack.py) pins the primary, [central reader](../../../../../../reciprocal_seam/level202_observer.cpp), [seven-receiver reader](../../../../../../reciprocal_seam_v4/openwave/slice202/peers.cpp), [packing rule](../../../../../../reciprocal_seam_v4/openwave/slice202/peers.py) and [small-sphere writer](../../../../../cloud/journal_all.cpp). The five source digests matched [the production inventory](../../../../../cloud/receipts/inputs.json).

The Collider source `science/reciprocal_seam_v5/primary.cpp` initializes visit byte 0 before the first comparison at every owner, including isolated and halo homes. Projection by $(0,1,1,1,1,1,2)$ gives precisely the initial load. At an attended home this is also the first public incoming load. At an isolate the preparation seal supplies that load. The journal uses only this coarse reading. A later label can have a different load.

Electric slots 0 through 2 start at −128. Every mutually enrolled comparison writes the charge change and its opposite, including zero. A decline or missing endpoint leaves −128. The primary audit enforces agreement with enrollment on every present link, including halo links. The booking writes to separate columns. All gateways from a core home must have a matched endpoint. [The prefix reader](../../prefix.cpp) checks the return sign at the opposite slot.

**2b · Which comparisons are certified.** For receiver $o$ let $d$ count shortest attended paths within the reporting core. Set $H=1+\min d(x)$ over core homes with an attended exit. Any path touching the halo takes at least $H$ contacts before its first halo visit. Thus every answer with $d<H$ uses only core paths, including every tie for first slot. Select the lowest receiver slot among shortest paths, reserving 3 for home. This matches the sealed prefix. Ring counts about C beyond C's own stop describe the internal comparison graph and need no claim of an observed C version there.

The [projection](../../prefix.py) supplies roots, key registration, mask, loads and matched services. It uses the halo only to recognize exits. Raw SHA-256 covers each retained row in ascending origin order as little-endian `<QIBB` for key, version, load and slot. The peer writer's intermediate 13-byte format packs the last two fields together. Its digest calculation expands them before hashing.

**Control on Level 3.** The [test](test_prefix.py) uses manifest SHA-256 `27d2885e379fd3a3a09e00d6f90ce41de0528bd15fa675a27fdffa66bdc31c4e`. Independent distances and first-slot selection reproduce all 1,633,286 memberships, both isolates 161 and 619, all absent entries and observer 0's raw digest. Terminal substitution changes 456 loads at observer 0. On a test core of 97 homes within eight native contacts, 27 attended exits give $H=9$ at observer 0. Keeping zero currents gives 69 origins before the cut. Discarding them gives one. Running the production prefix kernel on this cut at receivers 0, 1, 3, 64, 67, 128 and 192 reproduces the complete seven byte streams of lengths 69, 56, 79, 62, 54, 60 and 49 rows and the 32-name intersection. This is a deliberate small cut. It checks the code without repeating Level 202.

Set `OPH_V5_OBSERVATIONS` to the campaign observations directory. From RER run

~~~sh
python -B -m pytest -q -s -W error -p no:cacheprovider -o consider_namespace_packages=true \
  model/candidate_laws/reciprocal_seam_v5/research/holography/receivers/audit/prefix
~~~
