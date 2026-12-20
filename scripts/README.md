# Scripts

Python drivers, independent verifiers and report generators for each study. Run every script
from the repository root, for example:

```powershell
python scripts/tail/tail_run.py runs/tail-smoke --exe build/sdf_tail_bench --stage evaluation --grid 9 --smoke
```

The verifiers need NumPy and the figure scripts need Matplotlib
(`pip install -r requirements-analysis.txt`). The C++ executables come from the CMake build
described in the [main README](../README.md).

## Layout

Each folder holds one study or shared concern. File names keep their study prefix, so helpers are
imported by module name (`from tail_evidence import rows`) and provenance records that hash
helpers by file name stay readable.

Scripts that use shared helpers start by putting `scripts/common` on `sys.path` and importing
[`script_paths`](common/script_paths.py), which makes every `scripts/<folder>/` importable and
provides `ROOT`, `script_path(name)` and `source_file(path)`. Nothing needs installing.

### Shared helpers: `common/`

| Script | Purpose |
|---|---|
| [`script_paths.py`](common/script_paths.py) | Repository root, cross-folder imports, script and native-source lookup |
| [`hashing.py`](common/hashing.py) | Streaming SHA-256 used by every evidence writer and verifier |
| [`verification.py`](common/verification.py) | Explicit checks that stay active under `python -O` |
| [`study_run.py`](common/study_run.py) | Source snapshots, exit codes and manifests for tail, distortion, refinement and fidelity runs |
| [`generalization_common.py`](common/generalization_common.py) | Generalization protocol utilities: methods, caps, exact SDFs, decoders, manifests |

### Local CPU timings: `cpu/` ([guide](../docs/cpu-benchmark.md))

[`cpu_bench.py`](cpu/cpu_bench.py) measures one build or an alternating pair and validates
saved observations before reporting construction and query times.

### Mixed allocation: `pareto/` ([report](../docs/pareto-study.md))

[`pareto_study.py`](pareto/pareto_study.py) runs and verifies the fixed-cap experiment.
[`pareto_plot.py`](pareto/pareto_plot.py) plots the four objectives from the verified summary.

### Uncertain query mixtures: `robust/` ([report](../docs/robust-study.md))

[`robust_study.py`](robust/robust_study.py) verifies nine q8 fits per case, recomputes
validation decisions and compares held-out regret, tail errors and sign recall.

### Sampling variance and selection: `variance/` ([report](../docs/variance-study.md))

[`variance_study.py`](variance/variance_study.py) runs and verifies matched validation trials.
[`variance_plot.py`](variance/variance_plot.py) plots variance and regret by label budget.
[`variance_diagnostics.py`](variance/variance_diagnostics.py) checks field differences and reflections.

### First development sweep: `core/` ([report](../docs/development.md))

| Script | Purpose |
|---|---|
| [`sweep.py`](core/sweep.py) | Run a fixed development matrix and fingerprint every input; never overwrite runs |
| [`report.py`](core/report.py) | Aggregate seed-paired results and render comparison figures |
| [`make_fixtures.py`](core/make_fixtures.py) | Regenerate the small closed, triangulated fixtures in `fixtures/` |

### Allocation study: `allocation/` ([report](../docs/allocation-study.md))

| Script | Purpose |
|---|---|
| [`allocation_report.py`](allocation/allocation_report.py) | Validate paired allocation evidence and produce a portable report |
| [`verify_allocation.py`](allocation/verify_allocation.py) | Verify a frozen allocation run directory or evidence ZIP |

### Precision study: `precision/` ([report](../docs/precision-study.md))

| Script | Purpose |
|---|---|
| [`precision_evidence.py`](precision/precision_evidence.py) | Freeze source, run, verify packed evidence and report |
| [`precision_plots.py`](precision/precision_plots.py) | Figures from the frozen precision run |

### Tail study: `tail/` ([report](../docs/tail-study.md))

| Script | Purpose |
|---|---|
| [`tail_run.py`](tail/tail_run.py) | Run one frozen stage in a new directory, retaining partial failures and hashes |
| [`tail_evidence.py`](tail/tail_evidence.py) | Independent decoder, full-sample verification, summaries and archives |
| [`tail_plots.py`](tail/tail_plots.py) | Figures from verified tail results |
| [`tail_publication.py`](tail/tail_publication.py) | Add figures and an index to a verified evidence package |

### Distortion diagnostic: `distortion/` ([report](../docs/distortion-study.md))

| Script | Purpose |
|---|---|
| [`distortion_run.py`](distortion/distortion_run.py) | Freeze source/executable, then run the diagnostic |
| [`distortion_analysis.py`](distortion/distortion_analysis.py) | Independent packed verification, error decomposition, widths and fit coverage |
| [`distortion_report.py`](distortion/distortion_report.py) | Tables and figures linked to hashed raw evidence |

### Selective refinement: `refinement/` ([report](../docs/refinement-study.md))

| Script | Purpose |
|---|---|
| [`refinement_run.py`](refinement/refinement_run.py) | Freeze source/executable, then run a refinement experiment |
| [`refinement_select.py`](refinement/refinement_select.py) | Apply the predeclared fitting-only selection rule |
| [`refinement_verify_selection.py`](refinement/refinement_verify_selection.py) | Reconstruct depth-five residual ranks from saved fitting data |
| [`refinement_analysis.py`](refinement/refinement_analysis.py) | Independent verification and frozen recovery |
| [`refinement_report.py`](refinement/refinement_report.py) | Paired results and width diagnostics |

### Allocation coverage and fidelity: `fidelity/` ([report](../docs/fidelity-study.md))

| Script | Purpose |
|---|---|
| [`fidelity_run.py`](fidelity/fidelity_run.py) | Snapshot and execute an immutable fidelity experiment |
| [`fidelity_select.py`](fidelity/fidelity_select.py) | Freeze the development choice before fresh-seed evaluation |
| [`fidelity_verify_selection.py`](fidelity/fidelity_verify_selection.py) | Reconstruct depth-five residual ranks from saved fitting data |
| [`fidelity_verify.py`](fidelity/fidelity_verify.py) | Independent decoding, objectives, accounting and geometry checks |
| [`fidelity_report.py`](fidelity/fidelity_report.py) | Tables and figures from verified evidence |

### Generalization v1: `generalization_v1/` ([protocol](../docs/generalization-protocol.md), [report](../docs/generalization-v1/report.md))

| Script | Purpose |
|---|---|
| [`generalization_prepare.py`](generalization_v1/generalization_prepare.py) | Reference-only input qualification, development pilot and immutable freeze |
| [`generalization_oracle_audit.py`](generalization_v1/generalization_oracle_audit.py) | Pre-freeze EPECK versus EPICK construction audit |
| [`generalization_finish_references.py`](generalization_v1/generalization_finish_references.py) | Complete reference qualification with audited fast meshes |
| [`generalization_replace_wingnut.py`](generalization_v1/generalization_replace_wingnut.py) | Record the pre-freeze rejection and attributed replacement mesh |
| [`generalization_resource_pilot.py`](generalization_v1/generalization_resource_pilot.py) | Development-only 1 MiB frontier pilot with process peak memory |
| [`generalization_screen.py`](generalization_v1/generalization_screen.py) | Predeclared bounded development screen |
| [`generalization_screen_verify.py`](generalization_v1/generalization_screen_verify.py) | Independent audit of all saved development-screen fields |
| [`generalization_d7_screen.py`](generalization_v1/generalization_d7_screen.py) | Final bounded depth-seven development intervention |
| [`generalization_run.py`](generalization_v1/generalization_run.py) | Serial, immutable, resumable final jobs |
| [`generalization_verify.py`](generalization_v1/generalization_verify.py) | Independent decode, strict gates and Cartesian completeness |
| [`generalization_reproduce.py`](generalization_v1/generalization_reproduce.py) | Rebuild frozen source and reproduce crossings and adjacent failures |
| [`generalization_report.py`](generalization_v1/generalization_report.py) | Fixed-accuracy crossings, censoring, variation and timing |
| [`generalization_figures.py`](generalization_v1/generalization_figures.py) | Figures from verified data |

### Generalization v2: `generalization_v2/` ([final protocol](../docs/generalization-v2-final-protocol.md), [commands](../docs/generalization-v2/commands.md))

| Script | Purpose |
|---|---|
| [`generalization_v2_declare.py`](generalization_v2/generalization_v2_declare.py) | Record the predeclared intervention before any v2 fits |
| [`generalization_v2_rays.py`](generalization_v2/generalization_v2_rays.py) | Segmented field rays with algebraic polynomial roots |
| [`generalization_v2_feasibility.py`](generalization_v2/generalization_v2_feasibility.py) | Query-local full-depth controls and complete-ray checks |
| [`generalization_v2_oraclecheck.py`](generalization_v2/generalization_v2_oraclecheck.py) | Diagnostic corner distances and the Brucewick missing interval |
| [`generalization_v2_reassess.py`](generalization_v2/generalization_v2_reassess.py) | Versioned complete-ray reassessment of v1 (never changes v1 artifacts) |
| [`generalization_v2_prepare.py`](generalization_v2/generalization_v2_prepare.py) | Reference-only acquisition and qualification of fresh meshes |
| [`generalization_v2_run.py`](generalization_v2/generalization_v2_run.py) | Frozen held-out jobs in one owned heavy process |
| [`generalization_v2_resume.py`](generalization_v2/generalization_v2_resume.py) | Strict completion checks and resumable serial execution |
| [`generalization_v2_verify.py`](generalization_v2/generalization_v2_verify.py) | Independent decode, strict gates and Cartesian completeness |
| [`generalization_v2_reproduce.py`](generalization_v2/generalization_v2_reproduce.py) | Fresh-process frozen-source reproduction with baseline ray replays |
| [`generalization_v2_report.py`](generalization_v2/generalization_v2_report.py) | Report frozen verified rows without interpolating across budgets |
| [`generalization_v2_figures.py`](generalization_v2/generalization_v2_figures.py) | Figures from verified evidence |
| [`generalization_v2_publish.py`](generalization_v2/generalization_v2_publish.py) | Publish compact verified evidence and the current interpretation |

The numbered iterations that produced the published v2 evidence (`resume2`, `reproduce_amended3`,
`report_amended6`, `figures3`, `publish3`) are now these canonical files. The numbered files and
their superseded predecessors are preserved in commit `09ff910`.

### Compact mesh field: `compact/` ([plan](../docs/generalization-v2-compact-plan.md))

| Script | Purpose |
|---|---|
| [`compact_run.py`](compact/compact_run.py) | Immutable, resumable compact development jobs |
| [`compact_mesh.py`](compact/compact_mesh.py) | Independent serialized-mesh decoder and exact triangle-ray events |
| [`compact_verify.py`](compact/compact_verify.py) | Independent buffer, scalar, feature, ray, topology and oracle checks |

## Provenance

Many scripts hash their own source, or named helper scripts, into evidence manifests, and some
verifiers compare those hashes with sealed records under `runs/`. Records sealed before this
reorganization hold the hashes of the scripts at commit `09ff910`. Check out that commit to replay
a sealed, hash-bound check byte for byte. New runs record the current files.

## Formatting

Code is formatted with Black and linted with Ruff, both configured in
[`pyproject.toml`](../pyproject.toml):

```powershell
python -m black scripts tests
python -m ruff check scripts tests
```
