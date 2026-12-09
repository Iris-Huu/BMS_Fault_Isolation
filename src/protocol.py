"""Shared, unchanged numerical protocol for the frozen diagnosis experiments."""
from pathlib import Path
from scipy.stats import norm

ROOT = Path(__file__).resolve().parents[1]
PREP = ROOT / 'results/week3/preparation'
OUTPUT = ROOT / 'results/window_diagnosis/main'
DURATIONS = (10, 30, 60, 300, 600, 1800, 3600)
STATES = ['soc', 'v1_v', 'v2_v', 'temperature_c']
INPUTS = ['time_s', 'current_discharge_positive_a', 'ambient_input_c']
COVARIANCES = ['cycle3_colored', 'total_white', 'sensor_white']
AMBIENT = .35
ALPHA = 1 / 3600
POWER = .90
THRESHOLD = (norm.isf(ALPHA) + norm.ppf(POWER)) ** 2 / 2
WINDOWS = (600, 1800, 3600)
SEED = 20261206
REPEATS = 20
RESISTANCES = (10, 30, 100, 300, 1000)
BIASES = (-100, -50, -25, -10, 10, 25, 50, 100)
KEY = ['temperature_c', 'cycle', 'window_s']
METHODS = ['thermal_cusum', 'raw_voltage', 'voltage_soc_ekf', 'voltage_only']
WARMUP = 60
PREROLL = 300
