# Run logs

Console output of every run behind `../EPR-REAL-TRANSPORT.md`. The authoritative numbers are the
`.json` files in the parent directory; these are the logs as they appeared, kept for provenance.

Three of them need a note:

- **`epr-s2.log` was clobbered mid-run and has been regenerated from `epr_stage2_balanced.json`.**
  The remote-run helper originally synced the whole directory upward, including `runs/`, so launching
  a second job pushed the stale local copy of this log over the live one. rsync replaces the inode, so
  the running process kept writing to an unlinked file. The helper now syncs code only. No data was lost — the JSON is written at the end of the run
  and was unaffected.

- **`epr-cal.log` is superseded by `epr-cal2.log`.** It is the carrier calibration *before* the
  `τ_H` definition was fixed: `DWSCarrier` calibrated `D_B` on the weight-mean `Y_host`, which
  mislabels the axis when `Y_host` is as dispersed as real transport makes it (measured 1.3–1.7×
  slower than the `τ_H` requested). `D_B` is now solved by bisection so the detected field reaches
  1/e at exactly `τ_H`; `epr-cal2.log` is that measurement. Kept because the write-up cites the
  pre-fix numbers as the reason for the fix.

- **`epr-s3.log` is superseded by `epr-s3b.log`.** It held ONE photon subsample fixed across
  traces, which puts mask-realisation scatter outside the error bar; `epr-s3b.log` draws a fresh
  subset per trace. Both reach the same conclusion (no floor down to 8 photons), which is worth
  something on its own.
