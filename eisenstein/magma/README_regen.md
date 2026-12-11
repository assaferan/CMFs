# Regenerating the Eisenstein CMF data tables

This regenerates all `mf_*_eis` data tables for `Nk^2 <= B` with the corrected
Eisenstein constant term (`a0_num`), fixing [LMFDB/lmfdb#7034](https://github.com/LMFDB/lmfdb/issues/7034):
Eisenstein forms with a non-rational Hecke field previously stored `a0_num = 0`
(so the newform page showed no constant term). The generation fix is CMFs
commit `a4b8403`; this run reproduces the data with it.

## Files

- `data_to_tables.m` — `DoEverythingNk2UpTo` now takes `Jobs`/`JobId`/`DecomposeOnly`/`FormatOnly`
  so the expensive `DecomposeSpace` step can be split across cores. `Jobs=1` (the default) is
  the original single-process behavior, unchanged.
- `run_eisenstein.m` — command-line entry point (attaches `../../magma/mf.spec`, then runs
  `DoEverythingNk2UpTo`). Run it **from `eisenstein/magma/`**.
- `run_parallel.sh` — orchestrator: N parallel `DecomposeSpace` workers → concat+sort → format → manifest.

## Running on a many-core server

Works on any server with Magma and enough cores/disk (pick `NJOBS` to match the
available cores). Run it under `tmux`/`screen` so it survives disconnects.

```sh
cd CMFs/eisenstein/magma
tmux new -s eisregen                     # so it survives disconnects
./run_parallel.sh 4000 64 ../data        # B=4000, 64 workers, output to ../data
```

Phases (all logged under `eisenstein/magma/logs/`):
1. 64 Magma workers, each `DecomposeSpace` on its slice → `../data/Nk2_4000.m.txt_<i>`
2. concatenate + sort by `(N,k,char_orbit)` → `../data/Nk2_4000.m.txt` (matches a serial run)
3. one Magma process: dimension table + `Format*` → the `Nk2_mf_*_4000.m.txt` tables
4. writes `../data/MANIFEST_Nk2_4000.txt` (file list with sizes + line counts)

Notes:
- The conrey-labels file `../data/Nk2_conrey_4000.m.txt` already exists and is reused
  (`DO_CONREY` auto-detects; set `DO_CONREY=true ./run_parallel.sh ...` to force regeneration).
- `mf_hecke_cc_4000.m.txt` is large (~17 GB); ensure enough disk in `../data`.
- Env overrides: `MAGMA=/path/to/magma`, `KEEP_SLICES=true`, `SORT_TMP=/scratch`.

## Validation already done (B=100, local)

- Regenerated `a0_num` is now nonzero **and consistent** with `trace_a0_num`
  (e.g. `7.3.E.d.a`: `a0_num={-1,1}`, `Tr = -1 = trace_a0_num`; the exact vector depends on which
  root of the Hecke field polynomial the run picks as generator, see below); `qexp_display` shows the constant term.
- Parallel (`NJOBS=4`) vs serial output: **all tables byte-identical** (infile identical modulo the per-space timing field).

## Loading the results

The output `Nk2_mf_*_<B>.m.txt` files are colon-separated with a 2-line header
(column names, then Postgres types), matching the existing `mf_*_eis` tables:

| file | table |
|------|-------|
| `Nk2_mf_newspaces_<B>.m.txt`      | `mf_newspaces_eis` |
| `Nk2_mf_gamma1_<B>.m.txt`         | `mf_gamma1_eis` |
| `Nk2_mf_newforms_<B>.m.txt`       | `mf_newforms_eis` |
| `Nk2_mf_hecke_nf_<B>.m.txt`       | `mf_hecke_nf_eis`  ← carries the fixed `a0_num` |
| `Nk2_mf_hecke_traces_<B>.m.txt`   | `mf_hecke_traces_eis` |
| `Nk2_mf_hecke_lpolys_<B>.m.txt`   | `mf_hecke_lpolys_eis` |
| `Nk2_mf_hecke_charpolys_<B>.m.txt`| `mf_hecke_charpolys` |
| `Nk2_mf_hecke_cc_<B>.m.txt`       | `mf_hecke_cc_eis` |

After loading, spot-check on a previously-broken form:
`.../ModularForm/GL2/Q/holomorphic/7/3/E/d/a/` should show a nonzero constant term,
and `mf_hecke_nf_eis.a0_num` for `7.3.E.d.a` should be nonzero (not `[0,0]`).  It is `[0,-1]`
(`-nu`, with `a_2 = -3+4nu`) in the B=4000 data and `[-1,1]` (with `a_2 = 1-4nu`) in some smaller
runs: the two runs chose conjugate generators of `Q(zeta_6)`, related by `nu -> 1-nu`.

## Regenerating only `mf_hecke_cc` (e.g. after a change to `FormatHeckeCCData`)

`FormatHeckeCCData` depends only on the decomposition `../data/Nk2_<B>.m.txt` and the
conrey-labels file, so a change to it does not need a new `DecomposeSpace` run.
`run_hecke_cc.m` runs just this step, split by level (`N mod Jobs`):

```sh
cd CMFs/eisenstein/magma
# compile the package once, in a single process: parallel workers otherwise race to
# rewrite the .sig files ("Could not remove the invalid signature file")
printf 'AttachSpec("../../magma/mf.spec");\nload "data_to_tables.m";\nexit;\n' > /tmp/compile.m && magma -b /tmp/compile.m
for i in $(seq 0 31); do nice -n 19 magma -b B:=4000 Jobs:=32 JobId:=$i run_hecke_cc.m > logs/hecke_cc_$i.log 2>&1 & done; wait
for i in $(seq 0 31); do cat ../data/Nk2_mf_hecke_cc_4000.m.txt_$i; done > ../data/Nk2_mf_hecke_cc_4000.m.txt
```

Check that every log ends with `Wrote ... records` and that the counts add up (187911 for
B=4000).  Levels `N = 2 mod 4` contain no new Eisenstein forms except `2.2.E.a`, so those
jobs finish at once.  On hensel (128 cores) this took 11 minutes, against 5.4 hours in one process.

## Conventions in `mf_hecke_cc` (since CMFs `7507148`)

For `E_{psi,phi}` with `a_p = psi(p) + phi(p) p^(k-1)`:

- `an_normalized` is `a_n / n^((k-1)/2)`, as for cusp forms;
- `angles` has one entry per prime, null at bad primes: `theta_p = Arg(alpha_p)/(2 pi)` in
  `(-1/2, 1/2]`, where `alpha_p = phi(p) p^((k-1)/2)` is the larger root of
  `X^2 - a_p/p^((k-1)/2) X + chi(p)` (the other root is `beta_p = psi(p) p^(-(k-1)/2)`).
  These Satake parameters are not on the unit circle.

## Loading into the LMFDB

The `mf_*_eis` tables hold cusp forms as well as Eisenstein series, so do **not** `reload` them
from these files: that would delete the cusp forms.  Replace the Eisenstein rows by label
instead, e.g. `db.mf_hecke_cc_eis.update_from_file(file, sep=":")` (not in place, so it can be
undone with `reload_revert()`), and append the charpolys with
`db.mf_hecke_charpolys.copy_from(file, sep=":")` (the Eisenstein `hecke_orbit_code`s do not
occur among the cusp forms).  The writable database (`editor` on grace) is reachable from legendre.
