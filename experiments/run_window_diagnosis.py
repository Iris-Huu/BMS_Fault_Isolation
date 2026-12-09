"""Historical compatibility entry point; current diagnosis does not import it.

Implementation: archive/legacy_diagnosis/run_window_diagnosis.py
Current experiment: experiments/run_main_window_diagnosis.py
"""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

if __name__ == '__main__':
    import runpy
    print('Historical entry point: use run_main_window_diagnosis.py for the current method.', file=sys.stderr)
    runpy.run_module('archive.legacy_diagnosis.run_window_diagnosis', run_name='__main__')
else:
    # Preserve historical imports while keeping implementation out of active scripts.
    from archive.legacy_diagnosis.run_window_diagnosis import *
