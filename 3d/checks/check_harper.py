"""Check a magnetic response using an open strip in Landau gauge.

The comparison uses the simple lattice model for the singular part of the
massive symbol, not the interacting terminal action. The continued fraction
does not implement the momentum-space magnetic product rule.
"""
from math import pi, ceil

import numpy as np
from check_magnetic import I_mass


def diagonal(r, spin, flux, half_width, modes):
    """Middle diagonal of inverse at a real flux, averaged over two momenta."""
    p = np.arange(modes) * (2*pi/modes)
    base = r*r + 6 - 2*np.cos(p) + spin*flux

    def tail(direction):
        inv = 0.
        for i in range(half_width, 0, -1):
            inv = 1. / (base - 2*np.cos(p[:, None]+direction*i*flux) - inv)
        return inv

    return np.mean(1. / (base - 2*np.cos(p[:, None]) - tail(1) - tail(-1)))


def coefficient(r, h):
    # Each of the two conjugate real weights has spin +2 and -2.
    # The spin-zero vector and Goldstone terms cancel against ghosts.
    # Signed flux averaging is equivalent to the sum over opposite spins.
    half_width, modes = ceil(12/r), ceil(24/r)

    def symmetric(flux):
        return (diagonal(r, 2, flux, half_width, modes) +
                diagonal(r, 2, -flux, half_width, modes))

    origin = 2 * diagonal(r, 2, 0., half_width, modes)

    def estimate(step):
        return -2*r**3 * (symmetric(step) - origin) / step**2

    return (4*estimate(h/2) - estimate(h))/3


if __name__ == "__main__":
    for r in (.7, .35, .2, .125):
        measured = coefficient(r, .012*r*r)
        reference = -16*I_mass(r, 0) + 4*I_mass(r, 1)/3
        print(f"r={r:g}  flux difference {measured:.10f}  "
              f"integral {reference:.10f}  difference {measured-reference:+.2e}")
        assert abs(measured-reference) < 5e-7
    print("PASS  open strip and heat integral agree")
