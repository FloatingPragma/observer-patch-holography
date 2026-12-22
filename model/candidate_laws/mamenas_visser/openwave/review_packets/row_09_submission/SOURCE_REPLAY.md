# Replaying the exact nominated source

`source.tar.gz` contains the selected numerical/proof/runtime closure from local Git source90ac4204bdada0145c3ace0bc8599ff4e0d5845b. SOURCE_VERSION gives every file digest, original path and preserved legacy alias. The archive contains no virtual environment or downloaded dependencies. It is separate from the bounded standard-library headline.

```sh
python3 -I -B verify_source.py
tar -xzf source.tar.gz
cd source
```

Use the separately installed numerical environment described by model/requirements.txt and the copied source configuration. Run the exact full-source commands in COMMANDS.json from that extracted source root. Lean replays use its pinned toolchain, lake configuration and transitive source closure, with the separately installed Mathlib environment. The root integration records the actual clean-source commands, exits and source paths; an archive hash alone is no execution claim.

The source snapshot is local and the owner requested no PR or push. It is not an anonymously retrieved public eligible pin. Public reachability and a future exact outgoing release require their own verification and authorization.
