"""Test the longitudinal sheet outside the rooted tree slice.
This deliberately drops a hypothesis of the energy estimate. The result
illustrates why it is necessary to restrict the comparison to the slice.
All weights are full flat weights, phi is for a half-space on a line.
The first alias of the other two axes is the only contributing alias.
"""
from math import pi
import numpy as np


def sheet_pair(L, J=6, kappa=1, cd=1.e-6, period=128):
    assert period % 2 == 0 and L % 2 == 1
    y = np.arange(period)
    cut = np.where((y == 0) | (y > period // 2), 1., 0.)
    assert np.all(cut + cut[(1 - y) % period] == 1)
    p = 2 * pi * np.fft.fftfreq(period)
    cf = np.fft.fft(cut)/period
    l = np.arange(-(L // 2), L // 2 + 1)
    k = (p[:, None] + 2 * pi * l[None, :])/L
    box = np.sinc(L*k/(2*pi)) / np.sinc(k/(2*pi))
    b = box**J
    ebar_over_L = box * np.exp(-1j * (L - 1) * k / 2)
    g4inverse = 4 * np.sin(k[1:]/2)**2
    gprime = 1/kappa + np.sum(b[1:]**2 / g4inverse,axis=1) / L**2
    hprime = np.ones(period)
    hprime[1:] = 1 / (gprime * (4 * np.sin(p[1:]/2)**2))
    assert np.min(hprime) > cd
    jpair = cd + np.sqrt((hprime - cd)*(1 - cd))
    symbol = b * ebar_over_L * jpair[:, None]

    def get(x):
        num = np.sum(np.exp(1j*k*x)*symbol*cf[:, None])
        assert abs(num.imag) < 1.e-9
        return num.real
    x = (L+3)//2
    return get(x), get(L - x), get(x) + 1 - get(L - x)


if __name__ == "__main__":
    print("J=6 kappa=1 cd=1e-6 one-dimensional longitudinal mask")
    print(" L, P(x), P(x'), pair sum, L(1-pair sum)")
    for L in [3, 5, 9, 17, 33, 65, 129, 257, 513]:
        outside, inside, pair = sheet_pair(L)
        assert 1 < L * (1 - pair) < 1.3, "unexpected longitudinal sheet defect"
        print(f"{L:3d}  {outside:.8f}  {inside:.8f}  {pair:.8f}  {L*(1-pair):.8f}")
