"""Prior thermal design calculation and voltage-only composite GLR for R3/R4."""
import numpy as np
from scipy.stats import norm

from src.distinguishability import profile


def prior_temperature_resolution(sigma, effective_samples, alpha=1/3600, power=.9):
    """Mean-based Gaussian design requirement; distinct from calibrated GLR c."""
    if sigma <= 0 or effective_samples <= 0:
        raise ValueError('Positive sigma and effective sample count required')
    return float((norm.isf(alpha)+norm.ppf(power))*sigma/np.sqrt(effective_samples))


def environmental_precision(kappa, resistance, delta, relative_factor=2.):
    """Invert R*=kappa/(relative_factor*Delta_a+delta), b0 not measured/fitted.

    factor 2: two bounded explanations / canonical worst background.
    factor 1: declared centered background. Negative results mean infeasible even
    at zero ambient uncertainty, not a negative sensor-accuracy requirement.
    """
    budget = float(kappa/resistance-delta)
    return (budget/relative_factor if budget >= 0 else np.nan), budget >= 0


def voltage_glr(columns, bound):
    """H_i: free signed current bias + bounded ambient; H_s: g>=0 + ambient.

    These are separate single-fault explanations, not a generic voltage anomaly
    detector. Return a positive-part 2 log likelihood ratio in favor of ISC.
    """
    target,bias,short,ambient = columns
    null,b,a0 = profile(target,bias,ambient,bound)
    alt,g,a1 = profile(target,short,ambient,bound,rival_nonnegative=True)
    score = 2*(null-alt)
    tolerance = 1e-10*(1+float(target@target))
    return max(0.,score-tolerance),b,a0,g,a1


def _explained(pa,pr,aa,rr,cross,bound,nonnegative):
    """Constrained two-column regression in sufficient projection space."""
    if rr <= 0:
        a = np.clip(pa/aa,-bound,bound) if aa > 0 else np.zeros_like(pa)
        return 2*a*pa-a*a*aa
    perpendicular = max(aa-cross*cross/rr,0.)
    tolerance = 1e-12*max(aa,cross*cross/rr,1e-30)
    a = (np.clip((pa-cross*pr/rr)/perpendicular,-bound,bound)
         if perpendicular > tolerance else np.zeros_like(pa))
    amplitude = (pr-cross*a)/rr
    if nonnegative:
        boundary_a = np.clip(pa/aa,-bound,bound) if aa > 0 else np.zeros_like(pa)
        a = np.where(amplitude < 0,boundary_a,a)
        amplitude = np.maximum(amplitude,0.)
    return (2*a*pa+2*amplitude*pr-a*a*aa-amplitude*amplitude*rr
            -2*a*amplitude*cross)


def voltage_glr_projections(projections,gram):
    """Batch score without ||y||², which cancels between the two hypotheses.

    Ambient bounds are passed as a tuple with the Gram matrix to keep explicit
    the same constraint in both single-fault models.
    """
    gram,bound = gram
    values = np.asarray(projections)
    pa,pb,ps = values[...,0],values[...,1],values[...,2]
    aa,bb,ss = gram[0,0],gram[1,1],gram[2,2]
    null = _explained(pa,pb,aa,bb,gram[0,1],bound,False)
    alt = _explained(pa,ps,aa,ss,gram[0,2],bound,True)
    return np.maximum(alt-null-1e-10*(1+np.abs(null)+np.abs(alt)),0.)


def calibrate_voltage(features,bound,seed,simulations=8192):
    """Healthy-only q99 calibration analogous to R1, fitted H_i null."""
    if not features:
        return None,[],{}
    rng = np.random.default_rng(seed)
    rows = []
    for columns in features:
        target,bias,short,ambient = columns
        score,b,a0,_,_ = voltage_glr(columns,bound)
        basis = np.column_stack((ambient,bias,short))
        gram = basis.T@basis
        vals,vecs = np.linalg.eigh(gram)
        root = vecs*np.sqrt(np.maximum(vals,0.))
        samples = rng.standard_normal((simulations,3))@root.T+b*gram[1]+a0*gram[0]
        q99 = float(np.quantile(voltage_glr_projections(samples,(gram,bound)),.99,method='higher'))
        rows.append(dict(score=score,fitted_bias_a=b,fitted_ambient_c=a0,gaussian_q99=q99))
    empirical = float(np.quantile([r['score'] for r in rows],.99,method='higher'))
    gaussian = max(r['gaussian_q99'] for r in rows)
    return max(empirical,gaussian),rows,dict(empirical_q99=empirical,
        gaussian_q99=gaussian,healthy_windows=len(rows),simulations_per_window=simulations)
