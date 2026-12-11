#!/usr/bin/env bash
# Run in the owner's terminal after reviewing the completed numerical snapshot.
# No experiment or injection is rerun. No tags or remote history are overwritten.
set -euo pipefail
cd -- "$(dirname -- "$0")/.."

task_python="${BMS_PYTHON:-$HOME/miniforge3/envs/bms/bin/python}"
if [[ ! -x "$task_python" ]]; then
    printf '%s\n' 'Set BMS_PYTHON to the existing bms Python interpreter.' >&2
    exit 1
fi
export MPLCONFIGDIR="${TMPDIR:-/tmp}/bms-mpl"
"$task_python" -B tools/freeze_supervisor_revision.py \
    --output results/window_diagnosis/supervisor_revision_20261210 --verify

if [[ "$(git branch --show-current)" != main ]]; then
    printf '%s\n' 'Expected main; stop and inspect your branch.' >&2
    exit 1
fi
if ! git diff --cached --quiet; then
    printf '%s\n' 'Other changes are already staged; inspect them before publishing.' >&2
    exit 1
fi
git add -- README.md REVIEW_FOR_SUPERVISOR.md START_HERE.md \
    experiments/README.md results/README.md \
    paper/conclusion_zh_20261209.md paper/conclusion_zh_20261210.md \
    paper/writing_plan_zh_20261209.md \
    experiments/recalibrate_saved_revision.py experiments/run_structural_variants.py \
    src/structural_variants.py tests/check_supervisor_revision.py \
    tools/finalize_supervisor_revision.py tools/freeze_supervisor_revision.py \
    tools/publish_supervisor_revision.sh \
    results/window_diagnosis/supervisor_revision_20261210
if ! git diff --cached --quiet; then
    git commit -m "Recalibrate bounded-ambient GLR and freeze shape-based R1-R5 results"
fi
task_tag=bms-supervisor-20261210
if git show-ref --verify --quiet "refs/tags/$task_tag"; then
    if [[ "$(git rev-list -n 1 "$task_tag")" != "$(git rev-parse HEAD)" ]]; then
        printf '%s\n' 'The requested tag already points elsewhere; it was not overwritten.' >&2
        exit 1
    fi
else
    git tag -a "$task_tag" -m "Reviewed endpoint calibration, shape design budget, R50 comparison and R5"
fi
git push origin main
git push origin "refs/tags/$task_tag"
printf '%s\n' 'Published main and bms-supervisor-20261210.'
