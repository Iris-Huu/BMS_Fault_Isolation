"""Create/verify the local numerical snapshot after supervisor revision checks."""
import argparse
from datetime import datetime,timezone
import json
from pathlib import Path
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from src.preparation import file_digest


def run(output,verify=False):
    manifest=output/'freeze_manifest.json'
    if verify:
        data=json.loads(manifest.read_text())
        failed=[path for path,sha in data['files_sha256'].items()
                if not (ROOT/path).is_file() or file_digest(ROOT/path)!=sha]
        if failed: raise AssertionError(failed)
        print(f'Frozen snapshot verified: {len(data["files_sha256"])} files')
        return
    if manifest.exists(): raise ValueError('Snapshot exists; verify it or choose a new output.')
    receipt=json.loads((output/'review_receipt.json').read_text())
    tests=json.loads((output/'test_receipt.json').read_text())
    reproduction=json.loads((output/'reproduction_receipt.json').read_text())
    if not receipt['passed'] or tests['returncode']!=0 or not reproduction['passed']:
        raise ValueError('Review, tests and numerical reproduction must all pass')
    sources=list((ROOT/'src').rglob('*.py'))
    sources += [ROOT/p for p in ['experiments/recalibrate_saved_revision.py',
        'experiments/run_structural_variants.py','experiments/run_required_revision.py',
        'experiments/run_design_voltage_revision.py','tools/finalize_supervisor_revision.py',
        'tools/freeze_supervisor_revision.py','tools/publish_supervisor_revision.sh','tests/check_supervisor_revision.py',
        'tests/check_required_revision.py','tests/check_design_baseline.py',
        'tests/check_window_repair.py','requirements.txt','README.md','START_HERE.md',
        'REVIEW_FOR_SUPERVISOR.md','results/README.md','experiments/README.md',
        'paper/writing_plan_zh_20261209.md','paper/conclusion_zh_20261209.md',
        'paper/conclusion_zh_20261210.md']]
    for folder in [output,ROOT/'results/week3/preparation/model_v1',ROOT/'results/week3/preparation/noise']:
        sources.extend(p for p in folder.rglob('*') if p.is_file() and p!=manifest)
    sources += [ROOT/'results/week3/preparation/cycle3_effective_samples.csv']
    sources += list((ROOT/'results/week2/parameters').glob('ocv_*C.csv'))
    sha={str(p.relative_to(ROOT)):file_digest(p) for p in sorted(set(sources))}
    data=dict(status='local_numerical_snapshot_complete',created_utc=datetime.now(timezone.utc).isoformat(),
        intended_git_tag='bms-supervisor-20261210',
        git_head_before_snapshot=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),
        git_tag_status='Not asserted here; check git tag / remote separately',
        scope='No fault reinjection. Endpoint-Gaussian healthy calibration, shape engineering budget, prior-vs-empirical R50, R5. R6 intentionally not run.',
        fresh_environment_reproduction=False,
        numerical_reproduction='Healthy templates and all recalibrated scores reproduced in a separate directory using the current bms interpreter.',
        tests=tests,review=receipt,reproduction=reproduction,files_sha256=sha)
    manifest.write_text(json.dumps(data,indent=2,ensure_ascii=False)+'\n')
    print(f'Local numerical snapshot saved: {len(sha)} files')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--verify',action='store_true')
    args=parser.parse_args();run(args.output.resolve(),args.verify)
