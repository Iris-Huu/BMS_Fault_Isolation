"""Read-only pairing audits and aggregation of already computed window scores."""
import numpy as np
import pandas as pd
from src.protocol import KEY, REPEATS, RESISTANCES, BIASES, THRESHOLD

TRIAL_KEY = [*KEY, 'trial']


def audit(scores, predictions, coverage):
    assert not coverage.duplicated(KEY).any()
    assert not scores.duplicated([*TRIAL_KEY, 'fault', 'level']).any()
    assert not predictions.duplicated(TRIAL_KEY).any()
    healthy = scores[scores.fault.eq('healthy')]
    actual = healthy.groupby(KEY).size()
    expected = coverage.set_index(KEY).enrolled
    np.testing.assert_array_equal(actual.reindex(expected.index, fill_value=0), expected)
    assert not healthy.duplicated([*KEY, 'onset_s']).any()
    assert set(healthy[TRIAL_KEY].itertuples(index=False, name=None)) == set(
        predictions[TRIAL_KEY].itertuples(index=False, name=None))
    totals = scores.groupby(TRIAL_KEY).size()
    assert totals.eq(1 + len(RESISTANCES) + len(BIASES)).all()
    pairs = scores.merge(healthy[[*TRIAL_KEY, 'score', 'threshold', 'onset_s']],
                         on=TRIAL_KEY, validate='many_to_one', suffixes=('', '_control'))
    np.testing.assert_array_equal(pairs.healthy_score, pairs.score_control)
    np.testing.assert_array_equal(pairs.threshold, pairs.threshold_control)
    np.testing.assert_array_equal(pairs.onset_s, pairs.onset_s_control)
    bias = scores[scores.fault.eq('fi')]
    np.testing.assert_array_equal(bias.score, bias.healthy_score)
    assert set(bias.level) == set(BIASES)
    assert set(scores[scores.fault.eq('fisc')].level) == set(RESISTANCES)
    assert scores[scores.threshold.isna()].decision.isin(['uncalibrated', 'outside_ocv']).all()
    assert scores[scores.outside_ocv_samples.gt(0)].decision.eq('outside_ocv').all()
    assert scores.score.dropna().ge(0).all()
    valid = scores.threshold.notna() & scores.score.notna()
    np.testing.assert_array_equal(scores.loc[valid, 'decision'].eq('fisc'),
                                  scores.loc[valid, 'score'] > scores.loc[valid, 'threshold'])
    return healthy


def performance(scores, healthy):
    runs = scores[scores.fault.ne('healthy')].copy()
    runs['classified'] = runs.threshold.notna() & runs.score.notna()
    runs['correct'] = (runs.fault.eq('fisc') & runs.decision.eq('fisc')) | (
        runs.fault.eq('fi') & runs.decision.eq('fi_if_fault_known'))
    runs['correct_paired'] = runs.correct & runs.healthy_isc.eq(False)
    groups = runs.groupby([*KEY, 'fault', 'level'])
    rates = groups.agg(enrolled=('trial', 'size'), scored=('score', 'count'),
                       classified=('classified', 'sum'), correct=('correct', 'sum'),
                       correct_paired=('correct_paired', 'sum'), median_score=('score', 'median'),
                       median_delta_score=('delta_score', 'median')).reset_index()
    rates['correct_fraction'] = rates.correct.div(rates.classified.where(rates.classified > 0))
    rates['paired_correct_fraction'] = rates.correct_paired.div(
        rates.classified.where(rates.classified > 0))
    healthy = healthy.assign(classified=healthy.threshold.notna(), isc=healthy.decision.eq('fisc'))
    false = healthy.groupby(KEY).agg(healthy_windows=('trial', 'size'), classified=('classified', 'sum'),
                                    false_isc=('isc', 'sum'), median_mso1_c=('mso1_mean_c', 'median'),
                                    min_mso1_c=('mso1_mean_c', 'min'), max_mso1_c=('mso1_mean_c', 'max')
                                    ).reset_index()
    false['false_isc_fraction'] = false.false_isc.div(false.classified.where(false.classified > 0))
    return rates, false


def highest_contiguous(passing):
    if not passing[0]:
        return np.nan, 'below_10'
    for k, passes in enumerate(passing[1:], 1):
        if not passes:
            return RESISTANCES[k - 1], 'within_grid'
    return RESISTANCES[-1], 'at_least_1000'


def boundaries(rates, predictions, coverage):
    rows = []
    for row in coverage.itertuples(index=False):
        temperature, cycle, duration = row.temperature_c, row.cycle, row.window_s
        subset = predictions[(predictions.temperature_c == temperature) & (predictions.cycle == cycle) &
                             (predictions.window_s == duration)]
        observed = rates[(rates.temperature_c == temperature) & (rates.cycle == cycle) &
                         (rates.window_s == duration) & rates.fault.eq('fisc')].set_index('level')
        pred_rates = [(subset[f'D_R{r}'] >= THRESHOLD).mean() for r in RESISTANCES]
        if subset.empty:
            pred, pred_status = np.nan, 'no_eligible_windows'
        else:
            pred, pred_status = highest_contiguous([r >= .9 for r in pred_rates])
        if row.enrolled < REPEATS:
            emp, emp_status = np.nan, 'insufficient_coverage'
        elif not row.calibrated:
            emp, emp_status = np.nan, 'uncalibrated'
        elif len(observed) != len(RESISTANCES) or observed.classified.min() < REPEATS:
            emp, emp_status = np.nan, 'insufficient_valid_injections'
        else:
            emp, emp_status = highest_contiguous(
                [observed.loc[r, 'paired_correct_fraction'] >= .9 for r in RESISTANCES])
        rows.append(dict(temperature_c=temperature, cycle=cycle, window_s=duration, enrolled=row.enrolled,
                         predicted_boundary_ohm=pred, predicted_status=pred_status,
                         estimated_boundary_ohm=emp, estimated_status=emp_status,
                         **{f'prediction_fraction_R{r}': rate for r, rate in zip(RESISTANCES, pred_rates)}))
    return pd.DataFrame(rows)
