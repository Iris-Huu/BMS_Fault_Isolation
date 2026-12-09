"""Numerical helpers for the December 8 R1/R2 protocol, separate from old runs."""
import numpy as np
from scipy.stats import beta

from src.diagnoser import thermal_glr_projections, thermal_window_glr


def nonoverlapping_starts(candidates, duration, rng):
    """Seeded random greedy packing; closed intervals share no observations.

    Different durations are separate experiments. This is maximal, not necessarily
    maximum-cardinality packing; neither the seed nor packing sees residuals.
    """
    candidates = sorted(set((int(part), int(start)) for part, start in candidates))
    chosen = []
    for index in rng.permutation(len(candidates)):
        part, start = candidates[index]
        if all(part != other or abs(start - previous) > duration
               for other, previous in chosen):
            chosen.append((part, start))
    return sorted(chosen)


def interval(k, n):
    """Exact binomial reference interval, not a claim of independent cells."""
    if not n:
        return np.nan, np.nan
    return (0. if k == 0 else float(beta.ppf(.025, k, n-k+1)),
            1. if k == n else float(beta.ppf(.975, k+1, n-k)))


def fixed_bound_calibration(features, bound, seed, simulations=8192):
    """Uniform max(empirical q99, worst fitted-null Gaussian q99) rule.

    Noise is simulated in sufficient projection space, never added to already
    noisy healthy data. Bound is a declared design input; no evaluation data enter.
    """
    if not features:
        return None, [], []
    rng = np.random.default_rng(seed)
    rows = []
    for target, ambient, short in features:
        basis = np.column_stack((ambient, short))
        gram = basis.T @ basis
        values, vectors = np.linalg.eigh(gram)
        root = vectors * np.sqrt(np.maximum(values, 0.))
        fitted = float(np.clip(target @ ambient / (ambient @ ambient), -bound, bound))
        projections = rng.standard_normal((simulations, 2)) @ root.T + fitted * gram[0]
        null = thermal_glr_projections(projections, gram, bound)
        rows.append(dict(score=thermal_window_glr(target, ambient, short, bound)[0],
                         fitted_offset_c=fitted,
                         gaussian_q99=float(np.quantile(null, .99, method='higher'))))
    empirical = float(np.quantile([r['score'] for r in rows], .99, method='higher'))
    gaussian = max(r['gaussian_q99'] for r in rows)
    return max(empirical, gaussian), rows, dict(empirical_q99=empirical,
        gaussian_q99=gaussian, healthy_windows=len(rows), simulations_per_window=simulations)


def design_rule(voltage, parameters, columns, bound, threshold):
    """Prior closed-form collinear approximation; no fault outcome enters.

    b0 is from the matched *healthy* background, as explicitly requested in R2.
    Also report the canonical worst case b0=-bound, and a background-aware stress
    prediction for healthy background minus bound. The latter does not replace
    the requested canonical worst case when reporting agreement.
    """
    target, ambient, short = columns
    aa = float(ambient @ ambient)
    kappa = float(np.mean(np.asarray(voltage[:-1]) ** 2) / parameters['hA_W_K'])
    b0 = float(target @ ambient / aa)
    delta = np.sqrt(threshold) / np.sqrt(aa) if threshold is not None else np.nan
    relative = float(np.linalg.norm(short-kappa*ambient) / max(np.linalg.norm(short), 1e-30))

    def boundary(offset):
        if threshold is None:
            return np.nan
        denominator = bound-offset+delta
        return float(kappa/denominator) if denominator > 0 else np.inf

    return dict(kappa_c_ohm=kappa, ambient_whitened_norm=np.sqrt(aa),
        b0_healthy_c=b0, delta_c=float(delta),
        benign_boundary_ohm=boundary(b0), canonical_worst_boundary_ohm=boundary(-bound),
        background_stress_boundary_ohm=boundary(b0-bound),
        healthy_offset_inside_bound=abs(b0) <= bound,
        short_ambient_collinearity_relative_error=relative)
