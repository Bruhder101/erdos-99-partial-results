"""Independent checks for the two partial claims in erdos99.tex.

Run with Python 3.10+ and the standard library. Rational checks certify
numerical margins. Floating-point geometry checks are finite regressions,
not a proof of any assertion about an infinite sequence.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import atan2, cos, isqrt, pi, radians, sin


def atan_bounds(q: int, pairs: int = 10) -> tuple[F, F]:
    """Consecutive even and odd partial sums bound arctan(1/q)."""
    lower = sum(F((-1) ** j, (2*j + 1) * q ** (2*j + 1))
                for j in range(2*pairs))
    return lower, lower + F(1, (4*pairs+1)*q**(4*pairs+1))


def rational_checks() -> None:
    # Machin's identity follows by applying the tangent addition law.
    a5, b5 = atan_bounds(5)
    a239, b239 = atan_bounds(239)
    pl, pu = 16*a5 - 4*b239, 16*b5 - 4*a239
    denom = 10 ** 25
    al = F(isqrt(3*denom*denom), 2*denom)
    au = al + F(1, 2*denom)
    assert F("3.14159") < pl < pu < F("3.14160")
    assert F("0.86602") < al < au < F("0.86603")
    assert al**2 < F(3, 4) < au**2

    # In the annular case, the discrete small-degree estimate suffices.
    assert pu * (1+au) < 6
    assert 2*(18-4*pu*au) > 2*pu*(1-al) + 7
    xl, xu = pl/9, pu/9
    jensen = 18*(xl**2/4 - xu**4/48 - au*xu**3/6)
    allowance = pu * (1-al)
    assert jensen > F("0.432") > F("0.422") > allowance
    # Repeat with only the coarse decimal inequalities printed in the paper.
    x0, x1 = F("3.14159")/9, F("3.14160")/9
    assert 18*(x0**2/4-x1**4/48-F("0.86603")*x1**3/6) > F("0.432")

    # Lower and upper bounds on 1-sqrt(1-sigma^2), by squaring.
    low, high = 1/pu - 1 + al, 1/pl - 1 + au
    assert 0 < low < high < 1
    assert low**2 > 1-(1-F("0.01713658076397"))**2
    assert high**2 < 1-(1-F("0.01713658076398"))**2
    assert F("0.1843")**2 > 1-F("0.983")**2
    # A single finite choice of design parameters, with room for o(1).
    block = 300_000
    bottom, top, spacing = F("0.134"), F("0.3182"), F("0.9829")
    assert bottom + al > 1 and pu * top < 1
    assert spacing * 2 > 1
    assert spacing**2 + (top-bottom)**2 == F("1.00002205")
    gain = F(999, 2000) * (F(block-6, block)/spacing - 1)
    c = F("0.00867")
    assert gain > c and c/(F(1,2)+c) > F("0.01704")
    print(f"Exact Jensen lower bound {float(jensen):.10f}, "
          f"allowance upper bound {float(allowance):.10f}")
    print("Exact density constant between 0.01713658076397 and 0.01713658076398")
    print(f"Fixed design gain per q >= {float(gain):.10f} in the limit, "
          f"usable c = {float(c):.5f}")


def verify_angular_system() -> None:
    """Use coordinates C=cos(t), S=sin(t)/sqrt(3) in all six sectors."""
    u = [(F(1), F(0)), (F(-1,2), F(1,2)), (F(-1,2), F(-1,2))]
    expected = [(0, 2), (2, 0), (0, -2)] * 2
    for sector in range(6):
        # In units of pi/6 the differences on a sector midpoint are odd.
        signs = [1 if (4*i - 2*sector - 1) % 12 < 6 else -1
                 for i in range(3)]
        assert abs(sum(signs)) == 1
        f0 = []
        for column in range(2):
            raw = [F(2, 3)*v[column]*(1 if column == 0 else 3) for v in u]
            correction = -sum(s*x for s, x in zip(signs, raw))/sum(signs)
            coeff = [x + correction for x in raw]
            assert sum(s*x for s, x in zip(signs, coeff)) == 0
            for row in range(2):
                assert sum(v[row]*x for v, x in zip(u, coeff)) == (column == row)
            f0.append(coeff[0])
        assert tuple(f0) == expected[sector]
    print("Exact vector and sign equations verified on all six open sectors")


def verify_forest_words() -> None:
    """Exhaust cyclic interval bit patterns for the transfer calculation."""
    total = 0
    for m in range(3, 18):
        for start in range(2*m):
            for length in range(2*m+1):
                bits = [int((i-start) % (2*m) < length) for i in range(2*m)]
                z = [a-b for a, b in zip(bits[:m], bits[m:])]
                for i, j, k in combinations(range(m), 3):
                    assert z[i]*z[k] <= min(z[i]*z[j], z[j]*z[k])
                indifferent = all(
                    z[r]*(z[i]-z[i+1]) == 0
                    for i in range(m-1) for r in range(m) if r not in (i, i+1)
                )
                if indifferent:
                    assert sum(x != 0 for x in z) <= 1 or len(set(z)) == 1
                    assert z[0]*z[-1] >= 0
                total += 1
    print(f"Two-forest order and equality implications verified on {total} cyclic words")


def direction(theta: float) -> complex:
    return complex(cos(theta), sin(theta))


def grid(w: int, angle: float) -> list[complex]:
    return [i + j*direction(angle) for i in range(w+1) for j in range(w+1)]


def sectors(s: int, angles: list[float], cyclic: bool) -> list[complex]:
    """Keep one copy of every vertex on a radial seam."""
    generators = list(map(direction, angles))
    if cyclic:
        generators.append(generators[0])
    points = [0j]
    for u, v in zip(generators, generators[1:]):
        points.extend(i*u + j*v for i in range(1, s+1) for j in range(s+1))
    if not cyclic:
        points.extend(j*generators[-1] for j in range(1, s+1))
    return points


def geometry(name: str, pts: list[complex], faces: int, boundary: int,
             nstrips: int, expected_defect: float, expected_degrees: Counter) -> None:
    """Recover contacts, faces, strips and the crossing graph from sites alone."""
    eps = 1e-8
    n = len(pts)
    neighbors = [[] for _ in pts]
    pairs = []
    edges = set()
    for i, j in combinations(range(n), 2):
        d = abs(pts[i]-pts[j])
        pairs.append(d)
        assert d >= 1-eps
        if d <= 1+eps:
            neighbors[i].append(j)
            neighbors[j].append(i)
            edges.add((i, j))
    diameter = max(pairs)
    h = sum(d > diameter-eps for d in pairs)
    assert n == faces+boundary//2+1 and len(edges) == 2*faces+boundary//2
    assert all(not set(neighbors[i]).intersection(neighbors[j]) for i, j in edges)
    assert len(edges)+h < 2*n-2
    for i, around in enumerate(neighbors):
        around.sort(key=lambda j: atan2((pts[j]-pts[i]).imag, (pts[j]-pts[i]).real))
    unvisited = {(i, j) for i, a in enumerate(neighbors) for j in a}
    bounded, outer = [], []
    while unvisited:
        first = min(unvisited)
        i, j = first
        circuit = []
        while True:
            unvisited.remove((i, j))
            circuit.append(i)
            around = neighbors[j]
            i, j = j, around[(around.index(i)-1) % len(around)]
            if (i, j) == first:
                break
        area2 = sum((pts[i].conjugate()*pts[j]).imag
                    for i, j in zip(circuit, circuit[1:]+circuit[:1]))
        (bounded if area2 > 0 else outer).append(circuit)
    assert len(bounded) == faces and len(outer) == 1 and len(outer[0]) == boundary
    assert all(len(q) == 4 for q in bounded)

    # Each strip is a component of the graph of opposite edges of rhombi.
    opposite = defaultdict(set)
    crossing_pairs = []
    absolute_defect = 0.
    # The signs can change only at an edge angle. Test one direction in
    # every intervening sector, with representatives up to reversal.
    cuts = sorted({round(atan2((pts[j]-pts[i]).imag, (pts[j]-pts[i]).real)
                         % pi, 11) for i, j in edges})
    if cuts[0]+pi-cuts[-1] < eps:
        cuts.pop()
    testers = [direction((t+z)/2) for t, z in zip(cuts, cuts[1:]+[cuts[0]+pi])]
    for q in bounded:
        sides = list(zip(q, q[1:]+q[:1]))
        vectors = [pts[j]-pts[i] for i, j in sides]
        assert abs(vectors[0]+vectors[2]) < eps
        assert abs(vectors[1]+vectors[3]) < eps
        for cut in testers:
            signs = [(cut.conjugate()*d).imag for d in vectors]
            assert min(map(abs, signs)) > eps
            assert sum(x > 0 for x in signs) == 2
        line = vectors[0].conjugate()*vectors[1]
        acute = atan2(abs(line.imag), abs(line.real))
        assert acute > pi/3
        absolute_defect += acute-pi/3
        sides = [tuple(sorted(e)) for e in sides]
        for a, b in [(sides[0], sides[2]), (sides[1], sides[3])]:
            opposite[a].add(b)
            opposite[b].add(a)
        crossing_pairs.append((sides[0], sides[1]))
    assert abs(absolute_defect-expected_defect) <= eps
    assert set(opposite) == edges and all(1 <= len(a) <= 2 for a in opposite.values())
    component = {}
    for edge in sorted(edges):
        if edge in component:
            continue
        todo = [edge]
        ends = 0
        while todo:
            e = todo.pop()
            if e not in component:
                component[e] = edge
                ends += len(opposite[e]) == 1
                todo.extend(opposite[e])
        assert ends == 2
    crossing = defaultdict(set)
    for e, f in crossing_pairs:
        a, b = component[e], component[f]
        assert a != b and b not in crossing[a]
        crossing[a].add(b)
        crossing[b].add(a)
    assert len(crossing) == nstrips
    assert Counter(map(len, crossing.values())) == expected_degrees
    assert all(not crossing[a].intersection(crossing[b])
               for a in crossing for b in crossing[a])
    hist = Counter(frozenset(v) for v in crossing.values())
    if name.startswith("sun"):
        assert len(hist) == 5 and set(hist.values()) == {nstrips//5}
        assert n == 5*(nstrips//5)**2+5*(nstrips//5)+1
    if name.startswith("grid"):
        assert len(hist) == 2 and h == 1
        assert 2*n-2-len(edges)-h == boundary//2-1
    print(f"{name:20s} n={n:4d}  rhombi={faces:4d}  outer={boundary:3d}  "
          f"strips={nstrips:3d}  K3=0  angular excess={absolute_defect:.8f}")


def small_sun_checks() -> None:
    """Certify the mixed rank in Appendix B by reduction modulo 11.

    In the real basis w0,w1 the radial unit vectors obey the recurrence
    w[i+2]=(phi-1)*w[i+1]-w[i]. All entries belong to Z[phi]. Changing
    basis applies a common invertible transformation to column blocks of
    the bar matrix, so its real rank is unchanged. Evaluation phi=4 in
    F_11 is a ring homomorphism. A nonzero minor there is nonzero over R.
    """
    p, phi = 11, 4
    assert (phi*phi-phi-1) % p == 0
    w = [(1, 0), (0, 1)]
    while len(w) < 7:
        w.append(tuple(((phi-1)*y-x) % p for x, y in zip(w[-2], w[-1])))
    assert w[5:] == w[:2]
    z = [tuple((x+y) % p for x, y in zip(w[i], w[i+1])) for i in range(5)]
    pts = w[:5] + z + [(0, 0)]
    bars = []
    for i in range(5):
        bars.extend([(10, i, phi-1), (i, i+5, 1), ((i+1) % 5, i+5, 1),
                     (5+i, 5+(i+2) % 5, -pow(2+phi, -1, p))])
    matrix = []
    for i, j, _ in bars:
        row = [0]*22
        for a in (0, 1):
            row[2*i+a] = (pts[i][a]-pts[j][a]) % p
            row[2*j+a] = -row[2*i+a] % p
        matrix.append(row)
    for col in range(22):
        assert sum(b[2]*r[col] for b, r in zip(bars, matrix)) % p == 0
    rank = 0
    for col in range(22):
        pivot = next((i for i in range(rank, 20) if matrix[i][col]), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        inverse = pow(matrix[rank][col], -1, p)
        for r in range(rank+1, 20):
            k = matrix[r][col]*inverse
            matrix[r] = [(a-k*b) % p for a, b in zip(matrix[r], matrix[rank])]
        rank += 1
    assert rank == 19

    # A horizontal integer coordinate here is in units of 1/2 and
    # a vertical step is sqrt(3)/2, so we compute 4*distance_squared.
    other = [(2*i+1-width, j) for j, width in enumerate((3, 4, 3, 2))
             for i in range(width)]
    squared4 = [(x-u)**2+3*(y-v)**2 for (x, y), (u, v) in combinations(other, 2)]
    assert len(other) == 12 and min(squared4) == 4 and max(squared4) == 36
    print("Exact 11-site sun rank certificate = 19, 12-site comparison diameter = 3")


def geometric_checks() -> None:
    for w in (2, 7, 18):
        geometry(f"grid {w} by {w}", grid(w, radians(61)), w*w, 4*w,
                 2*w, w*w*pi/180, Counter({w: 2*w}))
    for s in (2, 3, 5, 8, 12):
        eps = s**-3
        angles = [i*(pi/3+eps) for i in range(5)]
        geometry(f"sun {s} eps=1/s^3", sectors(s, angles, True), 5*s*s, 10*s,
                 5*s, 8/s, Counter({2*s: 5*s}))
        geometry(f"chain {s} eps=1/s^3", sectors(s, angles[:3], False), 2*s*s, 6*s,
                 3*s, 2/s, Counter({s: 2*s, 2*s: s}))


def round_disk_checks() -> None:
    """Check the contact count and the loss of mixed rank in Appendix C.

    These graphs can have leaves and bridges. Count complete rhombi
    directly in the generating sectors and test Euler via the actual
    distances. No boundary pinning is supplied.
    """
    for r in (4.7, 7, 12):
        theta = radians(61) if r == 4.7 else pi/3 + r**-3
        examples = {
            "grid": (0, theta, pi, pi + theta),
            "sun": (0, theta, 2*theta, 3*theta, 4*theta),
            "chain": (0, theta, 2*theta, pi + theta),
        }
        for name, angles in examples.items():
            pts, tiles, excess = [0j], 0, 0.
            ray = list(map(direction, angles))
            for u, v in zip(ray, ray[1:] + ray[:1]):
                # All indices are <= r/sin(60 degrees). At seams each
                # nonzero ray site is included in only one of two sectors.
                bound = int(r/sin(pi/3))+2
                sector = {(i, j) for i in range(bound) for j in range(bound)
                          if abs(i*u+j*v) <= r+1e-11}
                pts += [i*u+j*v for i, j in sector if i > 0]
                complete = sum({(i, j+1), (i+1, j), (i+1, j+1)} <= sector
                               for i, j in sector)
                tiles += complete
                z = u.conjugate()*v
                excess += complete*(atan2(abs(z.imag), abs(z.real))-pi/3)
            pairs = [abs(x-y) for x, y in combinations(pts, 2)]
            assert min(pairs) > 1-1e-8
            e = sum(d < 1+1e-8 for d in pairs)
            D = max(pairs)
            h = sum(d >= D-1e-8 for d in pairs)
            n = len(pts)
            assert 2*r-4 <= D <= 2*r+1e-9
            assert e-n+1 == tiles and 2*n-2-e+1e-8 >= D
            assert h < D and (2*n-2-e-h) > 0
            assert excess <= 4*(theta-pi/3)*tiles + 1e-8
            print(f"Round {name:5s} r={r:4.1f}    n={n:4d}  rhombi={tiles:4d}  "
                  f"h={h:2d}  mixed count deficit={2*n-2-e-h:3d}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so that all assertions are enabled.")
    rational_checks()
    verify_angular_system()
    verify_forest_words()
    small_sun_checks()
    geometric_checks()
    round_disk_checks()
    print("All checks passed. These checks do not certify the limiting arguments.")

