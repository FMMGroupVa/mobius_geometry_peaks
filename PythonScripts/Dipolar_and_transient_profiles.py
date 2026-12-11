"""Independent numerical checks of Supplementary S4–S7 (NumPy, SciPy)."""
import numpy as np
from scipy.optimize import brentq, least_squares


def r2(y, yh):
    return 1 - np.mean((y - yh) ** 2) / np.var(y)

# Analytic error constants.
s = brentq(lambda s: (3 * s * s - 1) ** 2 - 4 * s ** 5, 1.8198, 1.82)
print('S4', s, 2 / (3 * s * s - 1) - s ** (-3))
P = lambda y: 2 + y * y - 2 * y * (2 - y * y) ** 2
E = lambda y: y / (2 - y * y) - y * y
for a, b in [(0.2818, 0.282), (0.8587, 0.8589)]:
    y = brentq(P, a, b)
    print('S5', y, E(y))

# Symmetric dipole.
phi = np.linspace(-np.pi, np.pi, 200001)
V = np.cos(phi / 2) ** 3
H = 2 * np.sign(phi) * np.arccos(np.clip(np.cos(phi / 2) ** 1.5, 0, 1))
Hk = lambda k: 2 * np.arctan2(k * np.sin(phi / 2), np.cos(phi / 2))
Vk = lambda k: (1 + np.cos(Hk(k))) / 2
rmse = lambda y, yh: np.sqrt(np.mean((y - yh) ** 2))

def dHk(k):
    return 2 * np.sin(phi / 2) * np.cos(phi / 2) / (np.cos(phi / 2) ** 2 + k * k * np.sin(phi / 2) ** 2)
kp = brentq(lambda k: np.mean((Hk(k) - H) * dHk(k)), 0.1, 5, xtol=1e-14)
kv = brentq(lambda k: np.mean((Vk(k) - V) * (-0.5 * np.sin(Hk(k)) * dHk(k))), 0.1, 5, xtol=1e-14)
for k in [np.sqrt(1.5), kp, kv]:
    print('S6.1', f'{k:.6f}', f'{rmse(H, Hk(k)):.5f}', f'{rmse(V, Vk(k)):.5f}', f'{r2(V, Vk(k)):.5f}')

# Oriented dipoles.
phi = np.linspace(-np.pi, np.pi, 20001)
z = np.exp(1j * phi)
params = [(0, 0.144123, 0, 0), (15, 0.148108, 0.025129, -0.176716), (30, 0.15484, 0.047681, -0.367056), (45, 0.16236, 0.057825, -0.588156), (60, 0.183187, 0.041764, -0.863608), (75, 0.227384, 0.012014, -1.202047), (90, 0.253198, 0, -1.570796)]
for theta, p, q, eta in params:
    c, d = (np.cos(np.deg2rad(theta)), np.sin(np.deg2rad(theta)))
    Y = c * np.cos(phi / 2) ** 3 + d * np.sin(phi / 2) * np.cos(phi / 2) ** 2
    roots = [0] if abs(d) < 1e-12 else np.roots([2 * d, 3 * c, -d])
    ext = [0] + [(c + d * u) / (1 + u * u) ** 1.5 for u in roots]
    M, A = ((max(ext) + min(ext)) / 2, (max(ext) - min(ext)) / 2)
    r = np.hypot(p, q)
    a = (p + 1j * q) * np.tanh(r) / r if r else 0

    def predicted(params):
        p, q, eta = params
        r = np.hypot(p, q)
        a = (p + 1j * q) * np.tanh(r) / r if r else 0
        return M + A * np.real(np.exp(1j * eta) * (z - a) / (1 - np.conj(a) * z))
    Yh = predicted([p, q, eta])
    fit = least_squares(lambda par: predicted(par) - Y, [p, q, eta], ftol=1e-12, xtol=1e-12, gtol=1e-12)
    print('S6.2', theta, f'{r2(Y, Yh):.5f}', f'{100 * rmse(Y, Yh) / (2 * A):.2f}', f'{100 * np.max(np.abs(Y - Yh)) / (2 * A):.2f}', 'maximum parameter change', f'{np.max(np.abs(fit.x - [p, q, eta])):.2e}')

# Damped pressure profiles.
L = 7 * np.pi / 6
s = (1 + np.cos((2 * np.arange(5) + 1) * np.pi / 10)) / 2
u = np.linspace(0, L, 10001)
for r in [0.25, 0.5, 1, 1.48 / 1.21, 1.5, 2, 3]:
    f = lambda u: 2 * np.exp(-r * u) * np.cos(u + np.pi / 3)
    uj = L * s / (1 + r * L * (1 - s) / 2)
    fj = f(uj)
    mat = np.column_stack([np.ones(5), uj, uj ** 2, -fj * uj, -fj * uj ** 2])
    c0, c1, c2, q1, q2 = np.linalg.solve(mat, fj)
    disc = 4 * q2 - q1 * q1
    assert disc > 0
    mu = -q1 / (2 * q2)
    gamma = np.sqrt(disc) / (2 * q2)
    B = c2 / q2
    k = c1 - B * q1
    c = (c0 - B + k * mu) / (q2 * gamma ** 2)
    d = k / (q2 * gamma)
    Y = f(u)
    Yh = (c0 + c1 * u + c2 * u * u) / (1 + q1 * u + q2 * u * u)
    err = np.max(np.abs(Y - Yh))
    bound = err + (L / 10000) ** 2 / 8 * (2 * (1 + r * r) + 2 * np.hypot(c, d) / gamma ** 2)
    print('S7', f'{r:.5f}', f'{r2(Y, Yh):.6f}', f'{100 * bound:.6f}', 'disc', f'{disc:.6f}')
