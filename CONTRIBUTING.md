# Contributing

Issues and pull requests are welcome.

- Run `bash tests/test_smoke.sh` before submitting (needs `bcftools` and Python 3).
- Keep tool versions pinned in `environment.yml`; if you bump a version,
  rerun the full pipeline and update the results and README numbers from the
  committed evidence files — do not edit numbers by hand.
- Do not commit raw reads, BAMs, or reference FASTAs (see `.gitignore`);
  the pipeline downloads them with MD5 verification.
