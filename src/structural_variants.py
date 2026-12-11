"""R5 ambient variants of the unchanged constant-parameter symbolic model."""
import faultdiagnosistoolbox as fdt
import sympy as sym

from src.structural_model import build_battery_model


def build_variant(mode):
    base = build_battery_model(mode != 'nonthermal')
    if mode in ('nonthermal','known_ambient'):
        return base
    x,z,p = list(base.x),list(base.z),list(base.parameters)
    relations = [e.lhs-e.rhs if isinstance(e,sym.Equality) else list(e)
                 for e in base.syme]
    if mode == 'temperature_measurement_only':
        # Add a measured temperature variable without any thermal coupling.
        relations = [e for k,e in enumerate(relations) if k not in (11,13)]
        x.remove('dT')
        z.remove('T_amb')
        p = [v for v in p if v not in ('Cth','hA')]
    elif mode in ('unknown_ambient_signal','unknown_ambient_constant'):
        z.remove('T_amb')
        x.append('T_amb')
        if mode == 'unknown_ambient_constant':
            x.append('dT_amb')
            relations.extend([sym.Symbol('dT_amb'),fdt.DiffConstraint('dT_amb','T_amb')])
    else:
        raise ValueError(mode)
    return fdt.DiagnosisModel(dict(type='Symbolic',x=x,f=list(base.f),z=z,
        parameters=p,rels=relations),name=mode)
