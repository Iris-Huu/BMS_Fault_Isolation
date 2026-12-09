"""Regression checks against preserved code and saved results; no full experiment runs."""
import ast
from functools import lru_cache
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
import pandas as pd
from numpy.testing import assert_array_equal
from pandas.testing import assert_frame_equal
from scipy.linalg import cholesky

from src import experiment_data as data
from src import window_diagnosis as window
from src import online_detection as online
from src import evaluation
from src import protocol
from src.diagnoser import residuals
from src.inject import inject
from src.model import simulate
from src.output_paths import prepare_output, working_output


ROOT = Path(__file__).resolve().parents[1]
SNAPSHOT = ROOT / 'archive/frozen_20261206_code'


def definitions(path):
    return {node.name: node for node in ast.parse(path.read_text()).body
            if isinstance(node, ast.FunctionDef)}


def original_functions(path, names, namespace):
    """Load only original function definitions; never execute archived entry points."""
    nodes = definitions(SNAPSHOT / path)
    module = ast.Module(body=[nodes[name] for name in names], type_ignores=[])
    exec(compile(ast.fix_missing_locations(module), str(SNAPSHOT / path), 'exec'), namespace)
    return namespace


class DiagnosisRefactorChecks(unittest.TestCase):
    def test_shared_function_bodies_are_preserved(self):
        groups = [
            ('experiments/run_week3.py', 'src/experiment_data.py',
             ['read_records', 'rest_segments', 'standardize', 'noise_factor', 'datasets']),
            ('experiments/run_week45.py', 'src/experiment_data.py',
             ['nominal', 'grid_parts', 'parameters']),
            ('experiments/run_window_diagnosis.py', 'src/window_diagnosis.py',
             ['configure', 'windows_for', 'eligible', 'segment', 'feature',
              'temperature_factor', 'calibrate']),
            ('experiments/summarize_window_diagnosis.py', 'src/evaluation.py',
             ['audit', 'performance', 'highest_contiguous', 'boundaries']),
            ('experiments/run_week45.py', 'src/online_detection.py', ['scale', 'score']),
            ('experiments/run_online_diagnosis_comparison.py', 'src/online_detection.py', ['events']),
        ]
        for before, after, names in groups:
            old, new = definitions(SNAPSHOT / before), definitions(ROOT / after)
            for name in names:
                with self.subTest(file=after, function=name):
                    self.assertEqual(ast.dump(old[name]), ast.dump(new[name]))
        for script, names in [
            ('run_main_window_diagnosis.py', ['rest_blocks', 'supported_starts',
             'driving_long_calibration', 'choose_starts', 'predicted']),
            ('run_online_diagnosis_comparison.py', ['calibrate_online']),
            ('summarize_window_diagnosis.py', ['figure1', 'figure5', 'figure6']),
        ]:
            old = definitions(SNAPSHOT / 'experiments' / script)
            new = definitions(ROOT / 'experiments' / script)
            for name in names:
                with self.subTest(script=script, function=name):
                    self.assertEqual(ast.dump(old[name]), ast.dump(new[name]))

    def test_formal_import_graph_excludes_legacy_and_pilot(self):
        formal = {
            'experiments.run_main_window_diagnosis',
            'experiments.run_online_diagnosis_comparison',
            'experiments.summarize_window_diagnosis',
        }
        pending, seen = list(formal), set()
        while pending:
            module = pending.pop()
            if module in seen:
                continue
            seen.add(module)
            path = ROOT.joinpath(*module.split('.')).with_suffix('.py')
            tree = ast.parse(path.read_text())
            for node in ast.walk(tree):
                imported = ([node.module] if isinstance(node, ast.ImportFrom)
                            else [alias.name for alias in node.names]
                            if isinstance(node, ast.Import) else [])
                for name in imported:
                    if name and name.startswith(('experiments.', 'src.')):
                        if name.startswith('experiments.'):
                            self.assertIn(name, formal, f'{module} imports old experiment {name}')
                            self.assertFalse(module.startswith('src.'), module)
                        pending.append(name)

    def test_online_signals_and_scores_match_original_revised_method(self):
        namespace = dict(np=np, nominal=data.nominal, residuals=residuals)
        old = original_functions('experiments/run_week45.py', ['signals'], namespace)['signals']
        for temperature in (0, 10, 25):
            record = dict(cycle='UDDS', model_parameters=
                          f'results/week3/preparation/model_v1/{temperature}C.json')
            p, ocv = data.parameters(record)
            time = np.arange(181.)
            current = 0.8 + 0.5 * np.sin(time / 17.)
            ambient = np.full_like(time, temperature)
            initial = [.65, 0., 0., float(temperature)]
            base = data.nominal(time, current, ambient, p, ocv, initial)
            voltage = base.voltage_v.to_numpy() + 0.001 * np.sin(time / 7.)
            measured = base.temperature_c.to_numpy() + .01 * np.sin(time / 13.)
            for fault, magnitude in [('fi', -.05), ('fisc', .01), ('fisc', 1 / 300)]:
                im, vm, ym = inject(time, current, voltage, measured, ambient, p, ocv,
                                    initial, base, fault, magnitude, 60.)
                previous, heat = old(time, im, vm, ym, ambient, p, ocv, initial, .02)
                previous['thermal_cusum'] = heat[:, 0]
                current_signals = online.traces(time, im, vm, ym, ambient, p, ocv, initial)
                for method in protocol.METHODS:
                    with self.subTest(temperature=temperature, fault=fault, method=method):
                        assert_array_equal(current_signals[method], previous[method])
                        fit = online.scale(previous[method])
                        assert_array_equal(online.score(method, current_signals[method], fit),
                                           online.score(method, previous[method], fit))
                fits = {method: online.scale(previous[method]) for method in protocol.METHODS}
                thresholds = {method: 3. for method in protocol.METHODS}
                for method, events in online.events(current_signals, fits, thresholds).items():
                    expected = online.alarms(online.score(method, previous[method][60:], fits[method]), 3.) + 60
                    assert_array_equal(events, expected)

    def test_window_weighting_matches_original(self):
        # A short local covariance calculation checks moved wiring without
        # running recorded-window enrollment or threshold calibration.
        namespace = dict(np=np, pd=pd, lru_cache=lru_cache, cholesky=cholesky,
                         noise_factor=data.noise_factor,
                         voltage_driven_temperature=window.voltage_driven_temperature,
                         whiten_thermal_window=window.whiten_thermal_window)
        old = original_functions('experiments/run_window_diagnosis.py',
                                 ['temperature_factor', 'feature'], namespace)
        p, ocv = data.parameters(dict(cycle='UDDS', model_parameters=
                                     'results/week3/preparation/model_v1/10C.json'))
        time = np.arange(31.)
        current = np.full_like(time, .5)
        ambient = np.full_like(time, 10.)
        initial = [.7, 0., 0., 10.]
        base = data.nominal(time, current, ambient, p, ocv, initial)
        inputs = time, current, ambient, base.voltage_v.to_numpy(), base.temperature_c.to_numpy(), initial
        previous, prev_residual = old['feature'](inputs, p, ocv, 10, 30)
        actual, actual_residual = window.feature(inputs, p, ocv, 10, 30)
        assert_array_equal(actual, previous)
        assert_array_equal(actual_residual, prev_residual)

    def test_saved_pairing_performance_and_boundaries(self):
        folder = ROOT / 'results/window_diagnosis/main'
        scores = pd.read_csv(folder / 'scores.csv')
        predictions = pd.read_csv(folder / 'predictions.csv')
        coverage = pd.read_csv(folder / 'coverage.csv')
        healthy = evaluation.audit(scores, predictions, coverage)
        rates, false = evaluation.performance(scores, healthy)
        boundary = evaluation.boundaries(rates, predictions, coverage)
        for name, actual in [('isolation_performance', rates), ('healthy_false_isc', false),
                             ('predicted_observed_boundary', boundary)]:
            with self.subTest(table=name):
                expected = pd.read_csv(folder / f'{name}.csv')
                assert_frame_equal(actual.reset_index(drop=True), expected,
                                   check_dtype=False, rtol=1e-12, atol=1e-12)

    def test_output_directories_can_be_reused(self):
        # main is an editable working result directory, not an immutable release.
        self.assertEqual(working_output(ROOT / 'results/window_diagnosis/main'),
                         (ROOT / 'results/window_diagnosis/main').resolve())
        with tempfile.TemporaryDirectory(prefix='bms_refactor_test_') as directory:
            target = Path(directory) / 'new_run'
            self.assertEqual(prepare_output(target), target.resolve())
            evidence = target / 'existing.csv'
            evidence.write_text('existing result')
            self.assertEqual(working_output(target), target.resolve())
            self.assertEqual(prepare_output(target), target.resolve())
            self.assertEqual(evidence.read_text(), 'existing result')
            with self.assertRaises(ValueError):
                working_output(target / 'absent')


if __name__ == '__main__':
    unittest.main(verbosity=2)
