#!/usr/bin/env python3
"""Offline checks of the four-corner crossing expansion. Python 3.9+, stdlib."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product

if not __debug__:
    raise SystemExit("Run without -O so that all checks execute.")


def exhaustive(w, h):
    """All crossings by flood fill, minimal sets, all unions, and Boolean inversion."""
    n = w * h
    left = sum(1 << (r*w) for r in range(h))
    right = left << (w-1)

    def crosses(mask):
        seen = left & mask
        while seen and not (seen & right):
            near = ((seen & ~right) << 1) | ((seen & ~left) >> 1)
            new = seen | (mask & (near | (seen << w) | (seen >> w)))
            if new == seen:
                return 0
            seen = new
        return int(bool(seen))

    table = [crosses(mask) for mask in range(1 << n)]
    num = sum(table)
    minimal = [s for s, hit in enumerate(table)
               if hit and not any(table[s ^ (1 << j)] for j in range(n) if s >> j & 1)]

    # Keep zero coefficients as well, so that keys cover every distinct union.
    unions = Counter({0: -1})
    for path in minimal:
        for s, value in list(unions.items()):
            unions[s | path] -= value
    del unions[0]
    for j in range(n):
        b = 1 << j
        for start in range(b, 1 << n, 2*b):
            for s in range(start, start+b):
                table[s] -= table[s-b]
    assert {s: v for s, v in enumerate(table) if v} == {s: v for s, v in unions.items() if v}
    return num, minimal, unions


def footprint(s, w, h):
    raw = sum(((s >> (r*w)) & ((1 << w)-1)) << (r*(w+1)) for r in range(h))
    raw |= raw << 1
    return bin(raw | (raw << (w+1))).count("1")


def witnesses(w, h):
    rows = [((1 << w)-1) << (w*r) for r in range(h)]
    chains = []
    for r in range(h-1):
        for a, b in [(r, r+1), (r+1, r)]:
            chain = [rows[b]]
            for j in range(1, w-1):
                start = ((1 << (j+1))-1) << (w*a)
                end = ((1 << (w-j))-1) << (w*b+j)
                chain.append(start | end)
            chain.append(rows[a])
            chains.append(chain)
    return rows, chains


def check_row_identity(rows, chains, unions, sizes, base):
    """Test all realizable patterns of true witnesses, including the empty one.

    Replacing a failed mask by the union of its true minimal paths preserves
    every witness indicator. Each such union occurs among the keys here.
    """
    pool = rows + [v for c in chains for v in c[1:-1]]
    for s in [0, *unions]:
        straight = [s & row == row for row in rows]
        active = [[row] if flag else [] for row, flag in zip(rows, straight)]
        value = sum(straight)
        double = sum(a and b for a, b in zip(straight, straight[1:]))
        for i, chain in enumerate(chains):
            r = i // 2
            on = [s & event == event for event in chain]
            if any(on):
                assert sum(on) == len(on)-on.index(True)-on[::-1].index(True)
            value += sum(on[1:-1]) - sum(a and b for a, b in zip(on, on[1:]))
            if any(on) and not (on[0] or on[-1]):
                assert not active[r]  # neither a straight nor the reverse direction
                active[r] = [event for event, flag in zip(chain, on) if flag]
        assert value == sum(map(bool, active)) - 2*double
        assert any(active) == any((s & u) == u for u in pool)
        for r, first in enumerate(active):
            for second in active[r+1:r+3]:
                assert all(sizes[u | v] >= base+4 for u in first for v in second)


def geometry(w, h):
    num, minimal, unions = exhaustive(w, h)
    if (w, h) == (3, 6):
        assert (num, len(minimal)) == (167337, 36)
    sizes = {s: footprint(s, w, h) for s in unions}
    base = 2*(w+1)
    rows, chains = witnesses(w, h)
    steps = [u for chain in chains for u in chain[1:-1]]
    edges = [(u, v) for chain in chains for u, v in zip(chain, chain[1:])]
    assert all(sizes[s] == base for s in rows)
    assert all(sizes[s] == base+2 for s in steps)
    for s in minimal:
        lo = ((s & -s).bit_length()-1) // w
        hi = (s.bit_length()-1) // w
        assert sizes[s] >= base + 2*(hi-lo)
    edge_set = {frozenset(e) for e in edges}
    for u, v in combinations(rows+steps, 2):
        if frozenset((u, v)) in edge_set:
            assert sizes[u | v] == base+3
        else:
            assert sizes[u | v] >= base+4
    assert all(sizes[u | v | z] >= base+4 for u, v, z in combinations(rows+steps, 3))
    expect = Counter(rows + steps)
    expect.subtract(u | v for u, v in edges)
    assert len(expect) == len(rows) + len(steps) + len(edges)
    assert set(s for s in minimal if sizes[s] <= base+3) == set(rows+steps)
    assert {s: v for s, v in unions.items() if sizes[s] <= base+3} == dict(expect)
    hist = [sum(v for s, v in unions.items() if sizes[s] == base+i) for i in range(4)]
    assert hist == [h, 0, 2*(h-1)*(w-2), -2*(h-1)*(w-1)]
    check_row_identity(rows, chains, unions, sizes, base)
    print(f"{w}x{h} masks={1 << (w*h)} crossing={num} minimal={len(minimal)} "
          f"unions={len(unions)} signed={hist}", flush=True)
    return unions, sizes


# Encode x=lambda, z=2*exp(lambda) as two independent indeterminates.
# A corner has unnormalized weights (2, 2*x, x^2, z-2-2*x-x^2).
# x-degree <= 56. The full 3x6 probability has denominator z^28.
BITS = 112
STRIDE = 57
X = 1 << BITS
Z = 1 << (BITS*STRIDE)


def direct_transfer():
    """All saturated count rows, grouped by their three adjacent pair sums."""
    weights = (2, 2*X, X*X, Z-2-2*X-X*X)
    raw = Counter()
    for row in product(range(4), repeat=4):
        key = tuple(min(3, a+b) for a, b in zip(row, row[1:]))
        mass = 1
        for count in row:
            mass *= weights[count]
        raw[key] += mass
    assert sum(raw.values()) == Z**4

    # A run of middle failures may have touched no side, left, or right.
    # A completed break never reenters the surviving states.
    state = {(a, 0): weight for a, weight in raw.items()}
    for _ in range(6):
        accum = Counter()
        for (a, bank), value in state.items():
            for b in raw:
                new = 0
                if a[1]+b[1] <= 2:
                    new = bank | int(a[0]+b[0] <= 2) | (int(a[2]+b[2] <= 2) << 1)
                if new != 3:
                    accum[b, new] += value
        state = {(b, bank): value * raw[b] for (b, bank), value in accum.items()}
    return Z**28 - sum(state.values())


def constrained_sums():
    """For each mask count just its covered corners using residual capacities."""
    @lru_cache(None)
    def moves(caps, below):
        covered = below | sum((u >= 0) << i for i, u in enumerate(caps))
        active = covered | (covered << 1)
        choices = [range(3) if active >> j & 1 else (0,) for j in range(4)]
        out = Counter()
        for line in product(*choices):
            sums = tuple(a+b for a, b in zip(line, line[1:]))
            if any(s > c for c, s in zip(caps, sums) if c >= 0):
                continue
            if any(s > 2 for j, s in enumerate(sums) if below >> j & 1):
                continue
            new = tuple(2-s if below >> j & 1 else -1 for j, s in enumerate(sums))
            # Covered positions contribute 2, 2*x, x^2 respectively.
            out[new] += (1 << (bin(active).count("1")-line.count(2))) * X**sum(line)
        return tuple(out.items())

    empty = (-1,)*3

    @lru_cache(None)
    def visit(s, caps=empty):
        if s == 0 and caps == empty:
            return 1
        return sum(weight * visit(s >> 3, new) for new, weight in moves(caps, s & 7))

    return visit


def coefficients(value, k):
    """Balanced digits of the signed x-polynomial, removing 2^k in z^k."""
    out = []
    while value:
        c = (value+X//2) % X - X//2
        out.append(F(c, 2**k))
        value = (value-c)//X
    assert len(out) <= 2*k+1
    return out


def falsifier():
    unions, sizes = geometry(3, 6)
    # Max l1 norm for the direct numerator is 11^28 (corner norms 2,2,1,6).
    # On the union side a covered corner costs at most 5 and a free z costs 1.
    # Degrees i+57*j are distinct, so balanced base-X evaluation is injective.
    mass = sum(abs(v) for v in unions.values())
    assert len(unions) == 5147 and mass == 6375
    assert 2*(mass * 5**28 + 11**28) < X
    joint = constrained_sums()
    grouped = Counter()
    for s, v in unions.items():
        grouped[sizes[s]] += v * joint(s)
    full = sum(value << (BITS*STRIDE*(28-k)) for k, value in grouped.items())
    assert direct_transfer() == full
    print("3x6 t=2 complete transfer identity PASS (28 corners, all lambda)", flush=True)
    polynomials = {k: coefficients(grouped[k], k) for k in range(8, 29)}
    assert sum(p[0] for p in polynomials.values() if p) == 1
    expected = {
        8: [6, 48, 192, 336, 264],
        9: [],
        10: [10, 100, 500, 1280, 1800, 1280, 490, 100, 10],
        11: [-20, -220, -1210, -3500, -5740, -5060, -2290, -480, F(-145, 4)],
    }
    for k, p in expected.items():
        assert polynomials[k] == p
        print(f"  C_{k}(x) ascending = [{', '.join(map(str, p)) or '0'}]")
    assert polynomials[12][0] == 13
    return polynomials


def threshold_one(mask, w, h):
    """Enumerate possible sets of corner ones. Each box may see at most one."""
    boxes = [3*(1 + (1 << (w+1))) << (r*(w+1)+c)
             for r in range(h) for c in range(w) if mask >> (r*w+c) & 1]
    sites = 0
    for box in boxes:
        sites |= box
    counts = Counter({0: 1})
    ones = sites
    while ones:
        if all(u & (u-1) == 0 for u in (ones & box for box in boxes)):
            counts[bin(ones).count("1")] += 1
        ones = (ones-1) & sites
    return [counts[j] for j in range(max(counts)+1)]


def obstruction_checks():
    unions, sizes = geometry(3, 2)
    by_size = Counter()
    for s, v in unions.items():
        by_size[sizes[s]] += v
    assert dict(by_size) == {8: 2, 10: 2, 11: -4, 12: 1}
    assert sum(F(v, 2**k) for k, v in by_size.items()) == F(33, 4096)
    print("3x2 t=0 P-T=q^12, exact P(q=1/2)=33/4096")

    _, _, narrow = exhaustive(2, 2)
    narrow_counts = Counter()
    for s, v in narrow.items():
        narrow_counts[footprint(s, 2, 2)] += v
    assert dict(narrow_counts) == {6: 2, 9: -1}
    q = F(15, 16)
    rows, lists = witnesses(3, 3)
    intensity = sum(q**footprint(s, 3, 3) for s in rows)
    for chain in lists:
        intensity += sum(q**footprint(s, 3, 3) for s in chain[1:-1])
        intensity -= sum(q**footprint(u | v, 3, 3) for u, v in zip(chain, chain[1:]))
    assert 8*q*q > 1 and intensity == -F(39, 512)*q**8
    print("2x2 t=0 P=2q^6-q^9, 3x3 t=0 q=15/16 T=-(39/512)q^8")

    _, chains = witnesses(4, 2)
    a, b, c, _ = chains[0]
    assert footprint(a | b, 4, 2) == footprint(b | c, 4, 2) == 13
    end = threshold_one(a | b, 4, 2)
    middle = threshold_one(b | c, 4, 2)
    assert end == [1, 13, 48, 56, 21, 2] and middle == [1, 13, 48, 60, 25]
    print(f"4x2 t=1 same footprint size, distinct weights {end} and {middle}")


def outward(lo, hi, places):
    """Endpoints as integers in units of 10^(-places), rounded outwards."""
    assert lo <= hi
    unit = 10**places
    return (lo*unit)//1, -((-hi*unit)//1)


def display(lo, hi, places):
    left, right = outward(lo, hi, places)
    return f"[{left},{right}]e-{places}"


def exp_minus(x, terms=160, places=100):
    """Bound exp(-x) by reciprocal positive Taylor sums, with geometric tail."""
    x = F(x)
    assert 0 <= x < terms+2
    term = part = F(1)
    for j in range(1, terms+1):
        term *= x/j
        part += term
    tail = term*x/(terms+1)/(1-x/(terms+2))
    low, high = outward(1/(part+tail), 1/part, places)
    return F(low, 10**places), F(high, 10**places)


def numerical_checks(polynomials):
    # W=3 and t=2 throughout. Only the H=6 probability is evaluated directly.
    x = 16
    a, b = exp_minus(x)
    qlo, qhi = ((1+x+F(x*x, 2))*u for u in (a, b))
    assert 0 < qlo <= qhi and 8*qhi*qhi < 1

    def evaluate(h, full=False):
        assert h == 6 or not full
        lo = hi = F(0)
        for k, poly in polynomials.items():
            if not full and k > 11:
                continue
            c = sum(v*x**j for j, v in enumerate(poly))
            if h != 6:
                c *= F(h, 6) if k == 8 else F(h-1, 5)
            lo += c*(a if c >= 0 else b)**k
            hi += c*(b if c >= 0 else a)**k
        return lo, hi

    def bound(h, q, local):
        return h*q**12 * (64 + 512/(1-8*q*q) + local)

    strong, requested = 3*3**2, 13*3**2 + 9*3**3
    pl, pu = evaluate(6, full=True)
    tl, tu = evaluate(6)
    # T-T^2/2 <= 1-exp(-T) <= T. Compare to a LOWER bound on the error budget.
    dl, du = pl-tu, pu-tl+tu**2/2
    assert 0 < tl <= tu < pl <= pu < 1
    assert 0 < dl <= du <= bound(6, qlo, strong)
    print("3x6 t=2 lambda=16 P=" + display(pl, pu, 60)
          + " error=" + display(dl, du, 83))
    print("  stronger budget=" + display(bound(6, qlo, strong), bound(6, qhi, strong), 65))
    h = 2*10**49
    tl, tu = evaluate(h)
    assert 1 < tl <= tu < 2
    # Bound exp(-T) at both outward-rounded endpoints using monotonicity.
    lower, upper = outward(tl, tu, 30)
    al = 1 - exp_minus(F(lower, 10**30), 50, 35)[1]
    au = 1 - exp_minus(F(upper, 10**30), 50, 35)[0]
    err = bound(h, qhi, strong)
    assert 0 < err < F(43, 10**7) and 0 < al-err < au+err < 1
    assert err < bound(h, qhi, requested) < F(67, 10**7)
    print("3x(2*10^49) t=2 lambda=16 T=" + display(tl, tu, 12)
          + " 1-exp(-T)=" + display(al, au, 12))
    print("  theorem enclosure for P=" + display(al-err, au+err, 9)
          + " stronger error < 4.3e-6, requested error < 6.7e-6")


if __name__ == "__main__":
    polys = falsifier()
    obstruction_checks()
    for width, height in ((3, 1), (3, 3), (4, 4), (5, 3), (10, 2)):
        geometry(width, height)
    numerical_checks(polys)
    print("PASS: all offline finite checks")
