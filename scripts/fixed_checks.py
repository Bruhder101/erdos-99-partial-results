"""Finite stress tests for the local obstruction in fixed-n.tex.

Python 3.10+, standard library only. Runs at a few finite odd orders.
This checks the collar geometry and actual directed paths in floating
point. The estimates for all sufficiently large q are in the supplement.
"""
from cmath import exp, phase
from math import cos, pi, sin, sqrt


def unit(t: float) -> complex:
    return exp(1j*t)


def verify(q: int) -> None:
    assert q % 2 == 1
    gamma = pi/q
    r = 1/(2*sin(gamma))
    R = r*cos(gamma/2)
    ell = 1+r**-4
    rho = r*cos(gamma)-sqrt(ell*ell-.25)
    m = q-17
    s = ell/(2*sin(pi/m))
    outer = [r*unit(2*j*gamma) for j in range(q)]
    inner = [s*unit(2*pi*j/m) for j in range(m)]
    eps = 3e-12

    def nearest(z):
        return round(phase(z)*m/(2*pi)) % m

    # Two blockers face a given gap except at the one unpaired end.
    blockers, helpers, links = [], [], []
    for j in range(0, q, 2):
        single = j == q-1
        axis = unit((2*j + (0 if single else 1))*gamma)
        b = (r-ell if single else rho)*axis
        blockers.append(b)

        def helper(x):
            return b + axis*(-sqrt(ell*ell-x*x)+1j*x)

        def gap(x):
            z = helper(x)
            return abs(z-inner[nearest(z)])-ell

        left, right = 0., .8
        assert gap(left) < 0 < gap(right)
        for _ in range(57):
            mid = (left+right)/2
            if gap(mid) < 0:
                left = mid
            else:
                right = mid
        z = helper(right)
        helpers.append(z)
        links.append(nearest(z))
        assert abs(gap(right)) < eps
        assert abs(abs(z-b)-ell) < eps
        for p in outer[j:j+2]:
            assert abs(abs(p-b)-ell) < eps
            assert abs((1-1/r**2)*p-b) < 1

    # Check all non-hull pairs in the collar, including the inner ring.
    new = blockers+helpers+inner
    shortest = min(abs(x-y) for i, x in enumerate(new) for y in new[:i]+outer)
    assert shortest >= ell-eps and shortest > 1
    assert max(map(abs, new)) < r*cos(gamma)
    # The forbidden arc of angular radius psi at the largest proposed radius.
    psi = gamma+1/(50*r*r)
    assert abs(R*unit(psi)-rho) < 1
    assert 2*R*psi > 1+1/(50*r)

    # Build the actual paths. Accumulate first-contact travel with the
    # rationalized formula to avoid subtracting nearly equal projections.
    worst_ratio = 0.
    fewest = 10*q
    for j, p in enumerate(outer):
        a = j//2
        first = links[a]
        sign = 1 if phase(inner[first]/p) >= 0 else -1
        end = min(range(len(links)-1),
                  key=lambda b: abs(phase(inner[links[b]]/p)-sign*7*pi/8))
        distance = sign*phase(inner[links[end]]/p)
        assert 5*pi/6 <= distance <= 11*pi/12
        count = (sign*(links[end]-first)) % m
        ring_run = [inner[(first+sign*k) % m] for k in range(count+1)]
        path = [p, blockers[a], helpers[a]] + ring_run
        path += [helpers[end], blockers[end], outer[2*end]]
        v = -p/r
        cost = 0.
        for x, y in zip(path, path[1:]):
            step = (y-x)*v.conjugate()
            assert abs(abs(step)-ell) < eps
            assert step.real > 0 and abs(step.imag) < 1
            cost += (abs(step)**2-1)/(step.real+sqrt(1-step.imag**2))
        assert cost < 1/r
        worst_ratio = max(worst_ratio, cost*r)
        fewest = min(fewest, len(path)-1)
    print(f"q={q:4d}, shortest non-hull pair > 1 by {shortest-1:.3g}, "
          f"min path = {fewest:3d} steps, max cost / flip = {worst_ratio:.6f}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O for the geometric checks.")
    for size in (101, 201, 401, 801, 1201):
        verify(size)

