"""Extracellular transfer fields in V/A; waveform current in mA, time in ms."""
from dataclasses import dataclass
import numpy as np


@dataclass(frozen=True)
class Pulse:
    """Charge-balanced pulses: a +1 phase of width_ms, a gap, then the -1 phase.
    The second phase mirrors the first unless recharge_ms is set: then it is a
    rectangular stand-in for an IPG's passive discharge, recharge_ms long at
    width_ms/recharge_ms of the amplitude (same charge). count pulses repeat
    at rate_hz."""
    start_ms: float = 5.
    width_ms: float = .3
    gap_ms: float = .02
    count: int = 1
    rate_hz: float = 50.
    recharge_ms: float = None

    @property
    def second_ms(self):
        return self.width_ms if self.recharge_ms is None else self.recharge_ms

    @property
    def period_ms(self):
        return 1000. / self.rate_hz

    def starts_ms(self):
        return [self.start_ms + k*self.period_ms for k in range(self.count)]

    @property
    def end_ms(self):
        return self.starts_ms()[-1] + self.width_ms + self.gap_ms + self.second_ms

    def vectors(self, stop_ms):
        if not all(np.isfinite([self.start_ms, self.width_ms, self.gap_ms, self.second_ms,
                                self.rate_hz, stop_ms])):
            raise ValueError('Pulse times must be finite')
        if self.start_ms <= 0 or self.width_ms <= 0 or self.gap_ms < 0 or self.second_ms <= 0:
            raise ValueError('Invalid pulse timing')
        if self.count < 1 or (self.count > 1 and
                              self.width_ms + self.gap_ms + self.second_ms >= self.period_ms):
            raise ValueError('Pulses must not overlap')
        if stop_ms <= self.end_ms:
            raise ValueError('Simulation must extend beyond the pulse')
        second = -self.width_ms / self.second_ms
        t, w = [0.], [0.]
        for a in self.starts_ms():
            b = a + self.width_ms
            c = b + self.gap_ms
            d = c + self.second_ms
            # Duplicate breakpoints preserve square steps under Vector.play(...,1).
            t += [a, a, b, b, c, c, d, d]
            w += [0, 1, 1, 0, 0, second, second, 0]
        return np.array(t + [stop_ms]), np.array(w + [0.])


def point_source_basis(xyz_um, electrodes_um, sigma_S_m=.2):
    xyz, electrodes = np.asarray(xyz_um,float), np.asarray(electrodes_um,float)
    if xyz.ndim != 2 or xyz.shape[1] != 3 or electrodes.ndim != 2 or electrodes.shape[1] != 3:
        raise ValueError('Coordinates must have shape (N,3)')
    if not np.isfinite(xyz).all() or not np.isfinite(electrodes).all() or not np.isfinite(sigma_S_m) or sigma_S_m <= 0:
        raise ValueError('Nonfinite coordinates or invalid conductivity')
    r_m = np.linalg.norm(xyz[None,:,:] - electrodes[:,None,:],axis=2)*1e-6
    if np.any(r_m == 0):
        raise ValueError('Point source coincides with a compartment')
    return 1/(4*np.pi*sigma_S_m*r_m)


def combine_basis(phi_V_A, weights):
    phi, weights = np.asarray(phi_V_A,float), np.asarray(weights,float)
    if phi.ndim != 2 or weights.shape != (phi.shape[0],):
        raise ValueError('Expected one weight per contact basis field')
    if not np.isfinite(phi).all() or not np.isfinite(weights).all() or not np.any(weights):
        raise ValueError('Fields must be finite and montage nonzero')
    if abs(weights.sum()) > 1e-10*max(1.,abs(weights).sum()):
        raise ValueError('This workflow requires a spatially balanced montage')
    return weights @ phi


def combine_cases(phi_V_A, basis, currents):
    """The montage `currents` (one per contact, A) from a case solution: row k
    of phi_V_A is the field of the current pattern basis[k] (cases x contacts).
    The montage must be a combination sum_k a_k basis[k] of the solved cases;
    anything else was never solved and is refused, not approximated."""
    phi, basis, currents = (np.asarray(x, float) for x in (phi_V_A, basis, currents))
    if phi.ndim != 2 or basis.ndim != 2 or basis.shape[0] != phi.shape[0] or currents.shape != (basis.shape[1],):
        raise ValueError('Expected one basis row per case field and one current per contact')
    if not np.isfinite(phi).all() or not np.isfinite(basis).all() or not np.isfinite(currents).all() \
            or not np.any(currents):
        raise ValueError('Fields must be finite and montage nonzero')
    if abs(currents.sum()) > 1e-10*max(1., abs(currents).sum()):
        raise ValueError('This workflow requires a spatially balanced montage')
    a = np.linalg.lstsq(basis.T, currents, rcond=None)[0]
    if np.abs(basis.T @ a - currents).max() > 1e-9*max(1., np.abs(currents).max()):
        raise ValueError('This montage is not a combination of the solved cases')
    return a @ phi
