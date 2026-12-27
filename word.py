"""One-sided test of finite rational words, in chronological order."""

import argparse
from fractions import Fraction
from flint import arb, ctx
from benchmark import locate, need


def duration(s):
    if not isinstance(s, str):
        raise ValueError("use strings for rational durations")
    q = Fraction(s)
    need(q > 0)
    return arb(q.numerator) / q.denominator


def evaluate(seq):
    need(len(seq) > 0 and len(seq) % 2 == 0)
    v = list(map(duration, seq))
    rates = []
    for j in (1, 2):
        a, b, c, d = map(arb, (1, 0, 0, 1))
        for s, t in zip(v[::2], v[1::2]):
            a, b = a + j * s * c, b + j * s * d
            C = (j * t).cos()
            Y = (j * t).sin()
            a, b, c, d = C * a + Y * c, C * b + Y * d, C * c - Y * a, C * d - Y * b
        need(1 in a * d - b * c)
        z = abs((a + d) / 2)
        rates.append(z.max(1).acosh() / sum(v) if z > 1 else arb(0) if z <= 1 else None)
    return rates


def exceeds(rates, bound):
    return all(r is not None and r > bound for r in rates)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("times", nargs="+")
    p.add_argument("--bits", type=int, default=220)
    args = p.parse_args()
    ctx.prec = max(180, args.bits)
    rates = evaluate(args.times)
    print("slow, fast:", rates)
    if not exceeds(rates, locate()[3]):
        raise SystemExit("NOT certified above benchmark")
    print("strict joint excess certified")
