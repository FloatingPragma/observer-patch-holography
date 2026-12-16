# Independent check of the five-contact identification

[Seven receivers](../README.md) · [Identification](../identity.py) · [With return slots](../early.json) · [Independent mount check](mount.json) · [Literal walks](walks.json)

**2b · Which origin do the observers mean?** On the [Level 202 overlap](../../../../cloud/receipts/level202-r13952/manifest.json), every matched origin has a different description after five contact steps. The description uses the seven pooled first versions and ingress slots, the common opening load, three signed currents including declines, and the corresponding return slots. The key numbers play no role in equality. Matching the histories and contacts and declaring the shared domain come first. This check concerns that pooled comparison. It does not infer which reports belong together from seven unlabelled lists.

**What a step adds.** Start with the local description, then append the three neighbours' previous descriptions in local slot order. An unavailable supplier has its own symbol. By induction, equality at depth $d$ means equality on every slot walk through length $d$. Replacing an equal class by a representative index preserves equality because representatives of distinct classes cannot coincide. Singletons remain distinct. The [test](test_audit.py) permutes home and journal indices independently and changes every name. Indistinguishable copies remain equal. One changed current reaches a test root at exactly six steps.

**1 · Registration.** [The scan](mount.py) checked all 152,773,440 shared origins against the mounted keys and reporting core, then checked all 458,320,320 directed slots against the native return registration and both current readings. There were 201,848,905 attended internal pairs and 39,506 attended exits. Exits carry the absence marker for a shared supplier. That distinction uses overlap membership. A return number is the partner's local slot at their common event. It carries wiring information and requires matching both ends. Asking for it at the most distant home can require one more hop.

**2a · A resolving measurement.** [Direct enumeration](walks.py) verifies the five example pairs first split at depths 1 through 5. For 1538022505 and 1538258025 all 121 walks through length four agree. The path **2, 1, 2, 0, 0** ends with currents **(−1, 0, 0)** and **(0, 0, 0)**. In their entire [C = 12,220 shell](shell.json), the 9,343 origins give 9,342 descriptions through four steps and 9,343 through five. No rival outside the shell shares C's version. This recount uses literal tuples. The [full counts](../early.json) use the audited global grouping. Uniqueness of a record gives no metric or elapsed time.

## Replay

Set `stage` to the directory holding the joined row file `v5-matched.bin` and its `contacts` folder, and `material` to the mounted Level 202 material directory. From the RER root run

~~~sh
a=model/candidate_laws/reciprocal_seam_v5/research/holography/receivers/audit
python -B "$a/mount.py" "$stage/v5-matched.bin" "$stage/contacts" "$material"
OPH_STAGED_202="$stage" python -B -m pytest -q -W error -p no:cacheprovider \
  -o consider_namespace_packages=true "$a"
~~~
