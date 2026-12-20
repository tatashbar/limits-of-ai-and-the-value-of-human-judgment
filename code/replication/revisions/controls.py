"""Appendix checks for the separate unbounded delay and incentive controls.

Run with python3 -B replication/revisions/controls.py from the project root.
All calculations use fractions. These checks require no external solver.
"""
from fractions import Fraction as Q


def inside_unit_disk(lag, gain_slope):
    """Schur recursion on descending coefficients of z^lag (z-1) + h."""
    f = [Q(1), Q(-1)] + [Q(0)] * lag
    f[-1] += gain_slope
    while len(f) > 1:
        if abs(f[-1]) >= abs(f[0]):
            return False
        f = [f[0] * f[j] - f[-1] * f[-1 - j] for j in range(len(f)-1)]
    return True


def impulse(lag, h, length):
    values = [Q(0)] * lag + [Q(1)]
    for _ in range(length-1):
        values.append(values[-1] - h * values[-1-lag])
    return values[lag:]


def check_delay():
    # Include the margins, the zero-gain case and a crossed reporting calendar.
    for lag, cutoff in enumerate([2, 1]):
        for numerator in range(0, 301):
            h = Q(numerator, 100)
            assert inside_unit_disk(lag, h) == (0 < h < cutoff)
        cycle = [1, -1] if lag == 0 else [1, 1, 0, -1, -1, 0]
        path = impulse(lag, Q(cutoff), 60)
        assert path == cycle * (60 // len(cycle))
        # Independent shocks of unit variance. Their scale g is omitted here.
        assert sum(x*x for x in path) == (60 if lag == 0 else 40)
    # Separate bracket checks for larger lags. No trigonometric rounding.
    for lag, low, high in [(2, 6180, 6181), (3, 4450, 4451), (4, 3472, 3473)]:
        assert inside_unit_disk(lag, Q(low, 10000))
        assert not inside_unit_disk(lag, Q(high, 10000))


def check_report():
    for a, b, c in [(Q(1), Q(1), Q(1)), (Q(3, 2), Q(2, 3), Q(5, 4))]:
        for g in (Q(1, 4), Q(1, 2), Q(2, 3)):
            m = b*g/c
            x = b*g/(a*c)
            for offset in (-m, -m/2, Q(0), m, 2*m):
                r = m + offset
                assert b*g*r-c*r*r/2 == b*g*m-c*m*m/2-c*offset*offset/2
            assert x-g*(a*x-m) == x
            for lag in (0, 1):
                history = [x] * lag + [x+1]
                response = impulse(lag, g*a, 24)
                for t in range(24):
                    assert history[-1]-x == response[t]
                    history.append(history[-1]-g*(a*history[-1-lag]-m))


def mean_var(n, rho, variance):
    assert n > 0 and variance >= 0
    assert n == 1 or Q(-1, n-1) <= rho <= 1
    total = sum(variance if i == j else rho*variance
                for i in range(n) for j in range(n))
    v = variance*(rho + (1-rho)/n)
    assert v == total/(n*n)
    return v


def covariance(lag, a, g, v):
    """Check the proposed covariance by one full companion matrix update."""
    h = g*a
    assert inside_unit_disk(lag, h)
    if lag == 0:
        V = g*g*v/(h*(2-h))
        C = (1-h)*V
        A = [[1-h, 0], [1, 0]]
    else:
        assert lag == 1
        V = g*g*v*(1+h)/(h*(1-h)*(2+h))
        C = V/(1+h)
        A = [[1, -h], [1, 0]]
    P = [[V, C], [C, V]]
    for i in range(2):
        for j in range(2):
            updated = sum(A[i][k]*P[k][l]*A[j][l]
                          for k in range(2) for l in range(2))
            if i == j == 0:
                updated += g*g*v
            assert updated == P[i][j]
    assert V >= abs(C)
    # Persistent case with unit mean error coefficient, entered with sign -g.
    loading = -1/a
    assert sum(A[0])*loading-g == loading
    return V, 2*(V-C), v*loading**2


def check_noise():
    for n in (1, 2, 4, 11):
        lo = Q(0) if n == 1 else Q(-1, n-1)
        for rho in (lo, Q(0), Q(1, 3), Q(1)):
            v = mean_var(n, rho, Q(2, 5))
            if n > 1 and rho == lo:
                assert v == 0
            for lag in (0, 1):
                for gain in (Q(1, 4), Q(1, 2), Q(3, 5)):
                    covariance(lag, Q(3, 2), gain, v)
    example = mean_var(4, Q(1, 3), Q(1))
    assert example == Q(1, 2)
    assert covariance(0, Q(1), Q(1, 2), example) == (Q(1, 6), Q(1, 6), Q(1, 2))
    assert covariance(1, Q(1), Q(1, 2), example) == (Q(3, 10), Q(1, 5), Q(1, 2))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Keep Python assertions enabled.')
    check_delay()
    check_report()
    check_noise()
    print('PASS delay, endpoint cycles, concealment, fresh and persistent errors')
