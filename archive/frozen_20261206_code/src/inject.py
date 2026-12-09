"""Semi-synthetic single-fault injection into measured cell signals."""
import numpy as np

from src.model import simulate


class InjectionOutsideOCVSupport(ValueError):
    """The simulated injected trajectory exceeds the calibrated OCV domain."""


def inject(time, current, voltage, temperature, ambient, parameters, ocv,
           initial, healthy, fault, magnitude, onset, *, require_supported_soc=False):
    """Return measured current, voltage and temperature with one fault added."""
    current, voltage, temperature = (np.array(x, dtype=float, copy=True)
                                     for x in (current, voltage, temperature))
    active = time >= onset
    if fault in ('fi', 'fv', 'fT'):
        channel = {'fi': current, 'fv': voltage, 'fT': temperature}[fault]
        channel[active] += magnitude
    elif fault in ('fisc', 'fQ', 'fR'):
        faulty = simulate(time, current, ambient, parameters, ocv,
                          soc0=initial[0], polarization0=initial[1:3],
                          temperature0=initial[3],
                          faults={fault: magnitude, 'onset_s': onset})
        outside = faulty.ocv_outside_supported_soc
        if require_supported_soc and outside.any():
            raise InjectionOutsideOCVSupport(int(outside.sum()))
        voltage += faulty.voltage_v.to_numpy() - healthy.voltage_v.to_numpy()
        temperature += (faulty.temperature_measurement_c.to_numpy()
                        - healthy.temperature_measurement_c.to_numpy())
    else:
        raise ValueError(f'Unknown fault: {fault}')
    return current, voltage, temperature
