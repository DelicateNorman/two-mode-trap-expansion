"""Bound weighted log norms on a full rectangle about the maximizer."""

from benchmark import arb, need, locate

S, T, W, B, D = locate()


def basis(j):
    # Real eigenvectors, contracting first. Scale the expanding vector.
    c = (j * T).cos()
    y = (j * T).sin()
    h = (D * D - 1).sqrt()

    def col(eigenvalue, k):
        x = eigenvalue - c + j * S * y
        n = (x * x + y * y).sqrt() * k
        return x / n, -y / n

    a, c0 = col((-1) ** j * (D - h), 1)
    b, d = col((-1) ** j * (D + h), arb(2) if j == 1 else arb(5) / 2)
    det = a * d - b * c0
    need(abs(det) > 0)
    return a, b, c0, d, det


P = {j: basis(j) for j in (1, 2)}


def components(j, A, E, F, H):
    a, b, c, d, det = P[j]
    r = A * a + E * c
    s = A * b + E * d
    t = F * a + H * c
    u = F * b + H * d
    return (d * r - b * t + c * s - a * u) / (2 * det), (
        d * s - b * u - c * r + a * t
    ) / (2 * det)


def dot(x, y):
    return x[0] * y[0] + x[1] * y[1]


def coeff(j):
    A = components(j, 0, j, 0, 0)
    B = components(j, 0, 1, -1, 0)
    C = components(j, 0, 0, 0, -j)
    return list(zip(A, B, C))


coeffs = {j: coeff(j) for j in (1, 2)}


def hessian(j, s, t):
    c = (j * t).cos()
    y = (j * t).sin()
    v, x, r, q = zip(
        *[
            (
                s * (a * c + b * y) + d * y,
                a * c + b * y,
                j * (s * (b * c - a * y) + d * c),
                j * (b * c - a * y),
            )
            for a, d, b in coeffs[j]
        ]
    )
    z = dot(v, v)
    need(z > 0)
    # asinh(sqrt(z))
    scale = 1 / (z * (1 + z)).sqrt()
    k = (1 + 2 * z) / (z * (1 + z))
    f = dot(v, x)
    g = dot(v, r)
    return (
        scale * (dot(x, x) - k * f * f),
        scale * (dot(x, r) + dot(v, q) - k * f * g),
        scale * (dot(r, r) - j * j * z - k * g * g),
    )


def check(s, t):
    u, v, w = [W * a + (1 - W) * b for a, b in zip(hessian(1, s, t), hessian(2, s, t))]
    return u < 0 and u * w > v * v


if __name__ == "__main__":
    print("central Hessians", [[x.str(7) for x in hessian(j, S, T)] for j in (1, 2)])
    need(S > arb(7) / 2 and S < arb(9) / 2 and T > arb(31) / 16 and T < arb(33) / 16)
    for i in range(64):
        for k in range(32):
            need(
                check(
                    arb(7) / 2 + arb(2 * i + 1, 1) / 128,
                    arb(31) / 16 + arb(2 * k + 1, 1) / 512,
                )
            )
    print("strict weighted concavity: 2048 closed boxes")


def exterior():
    need(all(abs(p[-1]) > arb(1) / 8 for p in P.values()))
    need(arb(650).log() < 32 * B and 32 * B > 1 and arb.pi() < 4)

    def gain(j, s, t):
        c = (j * t).cos()
        y = (j * t).sin()
        v = [(s * (a * c + b * y) + d * y).abs_upper() for a, d, b in coeffs[j]]
        return dot(v, v).sqrt().asinh()

    stack = [(arb(16), arb(29) / 8, arb(16), arb(2), 0)]
    counts = [0, 0, 0]
    deep = 0
    while stack:
        x, y, a, b, n = stack.pop()
        deep = max(n, deep)
        if x + a <= 1:
            counts[0] += 1
            continue
        if (
            x - a >= arb(7) / 2
            and x + a <= arb(9) / 2
            and y - b >= arb(31) / 16
            and y + b <= arb(33) / 16
        ):
            counts[1] += 1
            continue
        s = x + arb(0, a)
        t = y + arb(0, b)
        if W * gain(1, s, t) + (1 - W) * gain(2, s, t) < B * (x - a + y - b):
            counts[2] += 1
            continue
        if n >= 46:
            print("unresolved", x, y)
        need(n < 46)
        if a >= 4 * b:
            for sign in (1, -1):
                stack.append((x + sign * a / 2, y, a / 2, b, n + 1))
        else:
            for sign in (1, -1):
                stack.append((x, y + sign * b / 2, a, b / 2, n + 1))
    print("below cutoff, core, strict, depth", *counts, deep)


if __name__ == "__main__":
    exterior()
