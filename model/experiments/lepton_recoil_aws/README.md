# Dressed-charge recoil on EC2

The worker pool compares recoil records from the registered periodic Interval Echo
guide. Each case controls its own preparation and readout. The source archive binds
the exact experiment inputs, including the finite carrier used to construct the
guide. The search scope and observer instruments are documented with the experiment.
[Dressed-charge recoil](../../candidate_laws/interval_echo/openwave/row_11_spectrum/broad_recoil/)

## Stage the source

From RER, save this phase plan to a scratch directory as `plan.json`.

```json
{
  "commands": [
    {
      "name": "interval_echo",
      "module": "model.candidate_laws.interval_echo.openwave.row_11_spectrum.broad_recoil.measure",
      "timeout_seconds": 2950,
      "args": ["--output-dir", "{output}", "--workers", "16", "--seconds", "{seconds}"]
    }
  ]
}
```

The runner assigns each command its own output directory. It replaces
`{seconds}` with the phase limit minus the time allowed for worker cleanup.
`{workers}`, when used, expands to the process's CPU affinity count. A fixed
worker count bounds simultaneous memory use. The archive includes the imported
repository modules and each explicitly named data file.

```sh
PKG=model.experiments.lepton_recoil_aws.stage
BUNDLE_URI="s3://$BUCKET/bootstrap/$RUN_ID/bundle.tar.gz"
RESULTS_URI="s3://$BUCKET/runs/$RUN_ID"

DIGEST=$(python3 -m "$PKG" bundle \
  --plan "$WORK/plan.json" --output "$WORK/bundle.tar.gz" \
  --include model/executable_model/carriers/FEDERATION_LEVEL0.npz)
aws s3 cp "$WORK/bundle.tar.gz" "$BUNDLE_URI"
python3 -m "$PKG" user-data --bundle-uri "$BUNDLE_URI" \
  --bundle-sha256 "$DIGEST" --publish-uri "$RESULTS_URI" \
  --deadline-unix "$(($(date +%s) + 3600))" --output "$WORK/user-data.sh"
```

Launch an EBS-backed Amazon Linux 2023 Graviton instance with this user data,
an instance role that reads the staged source and reads and writes the run
prefix, and instance-initiated shutdown behavior set to `stop`. The
absolute cutoff covers setup, execution and publication. The runner reserves
150 seconds for final publication. The instance shuts down on script exit,
with an independent systemd timer covering a stalled bootstrap or runner.
[Instance-initiated shutdown](https://docs.aws.amazon.com/AWSEC2/latest/UserGuide/Using_ChangingInstanceInitiatedShutdownBehavior.html)

## Retrieve the records

`status.json` gives the active phase and points to the most recent verified
checkpoint archive. `complete.json` gives each phase's process outcome and
the byte count and SHA-256 of `records.tar.gz`. The archive contains the
per-case experiment JSON files, the source manifest, the plan, and the run
log. Read the experiment's `progress.json` for scientific coverage, including
checkpoints and time-limited cases. Use a distinct S3 prefix for each run.

```sh
aws s3 cp "$RESULTS_URI/complete.json" "$WORK/complete.json"
aws s3 cp "$RESULTS_URI/records.tar.gz" "$WORK/records.tar.gz"
shasum -a 256 "$WORK/records.tar.gz"
tar -tzf "$WORK/records.tar.gz"
```

Compare the digest with `records.sha256` in `complete.json` before terminating
the instance. A failed bootstrap leaves its exit record if the instance can
reach S3. The stopped instance retains the working disk for recovery.
