"""Independent numerical cross-checks, plus negative controls. Not a global bound."""

import mpmath as m
from benchmark import arb, need, locate
from products import hessian
from word import evaluate, exceeds

m.mp.dps = 72


def rot(t):
    return m.matrix([[m.cos(t), m.sin(t)], [-m.sin(t), m.cos(t)]])


def cell(j, s, t):
    return rot(j * t) * m.matrix([[1, j * s], [0, 1]])


def f(j, s, t):
    A = cell(j, s, t)
    return m.acosh(abs(A[0, 0] + A[1, 1]) / 2) / (s + t)


def stationary(s, t, w):
    def F(x, y):
        return w * f(1, x, y) + (1 - w) * f(2, x, y)

    return (
        f(1, s, t) - f(2, s, t),
        m.diff(lambda x: F(x, t), s),
        m.diff(lambda y: F(s, y), t),
    )


s, t, w = m.findroot(stationary, (4, 2, 0.95))
b = f(1, s, t)
print("coupled root", *(m.nstr(z, 32) for z in (s, t, w, b)))
S, T, W, B, D = locate()
for v, r in zip((s, t, w, b), (S, T, W, B)):
    need(arb(str(v)).overlaps(r))
g = m.findroot(lambda z: m.log(1 + 1 / z**2) / 2 - 1 - z * (m.pi / 2 + m.atan(z)), 0.24)
A = cell(2, 1 / g, m.pi / 2 + m.atan(g))
need(m.norm((A - m.eye(2)) ** 2) < m.mpf("1e-65") and m.norm(A - m.eye(2)) > 1)
print(
    "solo", m.nstr(g, 32), "parabolic residual", m.nstr(m.norm((A - m.eye(2)) ** 2), 4)
)


def cross(j):
    L, E = m.eig(cell(j, s, t))
    k = min(range(2), key=lambda i: abs(L[i]))
    Q = m.matrix(2)
    for i, index in enumerate((k, 1 - k)):
        v = E[:, index]
        Q[:, i] = (
            v / m.norm(v) * (1 if i == 0 else m.mpf(1) / 2 if j == 1 else m.mpf(2) / 5)
        )

    def lognorm(x, y):
        C = Q**-1 * cell(j, x, y) * Q
        return m.acosh(m.norm(C) ** 2 / 2) / 2

    for a, c in zip(((2, 0), (1, 1), (0, 2)), hessian(j, S, T)):
        need(arb(str(m.diff(lognorm, (s, t), a))).overlaps(c))
    print("second derivatives agree", j)


cross(1)
cross(2)


def pulse(j, y, e, inside_on):
    if inside_on:
        M = cell(j, e, t - y) * cell(j, s, y)
    else:
        M = cell(j, s - y, t) * cell(j, y, e)
    return m.acosh(abs(M[0, 0] + M[1, 1]) / 2) - b * (s + t + e)


for on in (False, True):
    for i in range(1, 20):
        y = (t if on else s) * i / 20
        v = m.diff(lambda e: w * pulse(1, y, e, on) + (1 - w) * pulse(2, y, e, on), 0)
        h = m.sinh(b * (s + t))
        if on:
            r = (
                s
                * m.sin(y)
                * m.sin(t - y)
                * (-w + 16 * (1 - w) * m.cos(y) * m.cos(t - y))
                / (2 * h)
            )
        else:
            r = (-w * m.sin(t) + 8 * (1 - w) * m.sin(2 * t)) * y * (s - y) / (2 * h)
        need(r < 0 and abs(r - v) < m.mpf("1e-64"))
print("38 interior insertion tests")


def factors(M):
    U, d, V = m.svd(M)
    if m.det(U) < 0:
        F = m.diag([1, -1])
        U, V = U * F, F * V
    need(m.det(U) > 0 and m.det(V) > 0)
    return U, m.log(d[0]), V


for j in (1, 2):
    M = cell(j, s, t) ** 7
    U, r, V = factors(M)
    a = m.mpf(5)
    phi = m.acos(m.sinh(a) / m.sinh(2 * r))
    N = M * V.T * rot(phi) * U.T * M
    L, q, H = factors(N)
    Y = L.T * N
    err = m.norm(Y * Y.T - m.diag([m.exp(2 * a), m.exp(-2 * a)]))
    need(err < m.mpf("1e-54"))
    print("covariance residual", j, m.nstr(err, 6))

u = evaluate(["3.92539", "1.98242"])
need(exceeds(u, arb("0.24117")) and u[0] < B and u[1] > B and not exceeds(u, B))
v = evaluate(["4", "9/5"])
need(v[0] > B and v[1] == 0 and not exceeds(v, B))
need(not exceeds([None, v[0]], B) and not exceeds([v[0], B], B))
for a in [[], ["3"], ["-1", "2"], ["0", "3"], ["nan", "1"]]:
    try:
        evaluate(a)
    except ValueError:
        continue
    raise RuntimeError("invalid word accepted")
print("positive control at lower target, nine rejections")
