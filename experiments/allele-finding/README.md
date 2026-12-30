# Allele-finding experiments

Not for merging. The code behind `/fh/fast/matsen_e/dralph/partis-germline-inference/af/REPORT.md` (results) and `/fh/fast/matsen_e/dralph/partis-germline-inference/plan.md` (plan), for issue #491: a replacement for partis's allele finding, tested together with allele removal (PR #500).

## Pieces

- `levelfree-frozen8.py`: the prototype allele finder (REPORT section 2.3). It runs on a recording of one `partis cache-parameters` run (`afrec.json`, written by `partis/allelefinder.py` with `PARTIS_AF_RECORD` set) and writes the new alleles per template. Earlier versions (`levelfree-v*.py`, `levelfree-frozen1-7.py`) are kept because the report cites them.
- `link.py`: tests each allele that removal removed as a new allele of each kept template (REPORT 4.3).
- `i1v2.py`: the neighbour test (called I1 before 2026-12-30): tests each allele removal kept for presence against its neighbours (REPORT 4.5). File names and output tags (`f8i1-*`) keep the old name.
- `protoplots.py`: plots for the three, written with `--plotdir`.
- `score.py` (single-gene af1 runs) and `score_e2e.py` (whole repertoires): missing and spurious alleles against the simulation, by sequence.
- Run scripts: `post_opt.sh` (prototype + link + neighbour test + score on one whole-repertoire run), `li_var.sh` / `i1_var.sh` (link and neighbour test, or the neighbour test alone, on an existing prototype output), `af1_var.sh` / `af1_li.sh` (the same on af1, at full size, 2,000 and 500 reads), `replay.sh` / `replay_g.sh` / `replay_g_wr.sh` (record a run), and the `run_*.sh` grid runs.
- Tables: `full_grid.py` (whole repertoires and af1, one row per variant), `af1_li_table.py`, `kc_table.py`, `lowx/bysource2.py`, `nonb/classify_all.py`.
- `go.py`: runs any of these under the partis venv, starts a script detached with its log, and waits for a line in a log.

## Paths

The scripts still use absolute paths under `/tmp/dralph/alrm/af/` on thneed, where they were written, and recordings and results under `/fh/fast/matsen_e/dralph/partis-germline-inference/`. To be moved: paths relative to this directory, af1's recordings to `/fh/fast`, and grid runs dispatched across the NFS hosts.
