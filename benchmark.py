"""Certified one-cell optimum and separating weight. All comparisons fail closed."""

from flint import arb, ctx

ctx.prec = 180


def need(x):
    if not x:
        raise ValueError("uncertified inequality")


def candidate(c):
    d = (2 * c * c + 1) / (4 * c - 1)
    y = (1 - c * c).sqrt()
    t = (-c).acos()
    s = 2 * (d - c) / y
    h = (d * d - 1).sqrt()
    B = d.acosh() / (s + t)
    p = y / 2 / h
    q = 2 * c * y / h
    w = (q - B) / (q - p)
    a = (y - s * c / 2) / h
    b = (4 * c * y - 2 * s * (2 * c * c - 1)) / h
    G = w * a + (1 - w) * b - B
    return G, s, t, w, B, d


def locate():
    lo = arb(39) / 100
    hi = arb(41) / 100
    need(candidate(lo)[0] > 0 and candidate(hi)[0] < 0)
    for _ in range(116):
        m = (lo + hi) / 2
        if candidate(m)[0] > 0:
            lo = m
        else:
            need(candidate(m)[0] < 0)
            hi = m
    c = lo.union(hi)
    G, s, t, w, B, d = candidate(c)
    need(0 in G and w > 16 * (1 - w) and w < 1 and d > 1 and s > 0 and t > 0)
    need(B > arb("0.24117773292012") and B < arb("0.24117773292013"))
    need(c > 0 and c < 1 and arb.pi() / 2 < t and t < arb.pi())
    return s, t, w, B, d


def outside():
    S, T, w, B, d = locate()
    need(1 - w < B and arb(33).log() < 16 * B and 16 * B > 1 and arb.pi() < 4)
    need(S > arb(7) / 2 and S < arb(9) / 2 and T > arb(31) / 16 and T < arb(33) / 16)
    # Cover a slightly longer t range than [0,pi] by restricting reduction
    # to the comparison domain [0,4]. All subdivision endpoints are dyadic.
    stack = [(arb(8), arb(2), arb(8), arb(2), 0)]
    counts = [0, 0, 0]
    deep = 0
    while stack:
        x, y, a, b, n = stack.pop()
        deep = max(n, deep)
        if (
            x - a >= arb(7) / 2
            and x + a <= arb(9) / 2
            and y - b >= arb(31) / 16
            and y + b <= arb(33) / 16
        ):
            counts[0] += 1
            continue
        s = x.union(x + a).union(x - a)
        t = y.union(y + b).union(y - b)

        def z(j):
            return abs((j * t).cos() - j * s * (j * t).sin() / 2).abs_upper()

        p = z(1)
        if (x + a <= 1 and y + b <= 1) or p <= 1:
            counts[1] += 1
            continue
        if w * p.acosh() + (1 - w) * z(2).max(1).acosh() < B * (x - a + y - b):
            counts[2] += 1
            continue
        if n >= 40:
            print("unresolved", x, y)
        need(n < 40)
        if a >= 4 * b:
            for sign in (1, -1):
                stack.append((x + sign * a / 2, y, a / 2, b, n + 1))
        else:
            for sign in (1, -1):
                stack.append((x, y + sign * b / 2, a, b / 2, n + 1))
    print("core, nonexpanding slow, strict, depth", *counts, deep)


if __name__ == "__main__":
    for name, v in zip(("s", "t", "weight", "rate", "half-trace"), locate()):
        print(name, v.str(26))
    outside()
