#!/usr/bin/env python3
"""Finite checks for noisy SignSGD with uniform noise. Python 3.8+, standard library.

All decisions use integers or rational enclosures. The output is a finite
audit of the proof. It does not extrapolate finite experiments to a theorem.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import ceil, floor, gcd, isqrt


Q = 1 << 112


def lcm(*values):
    """Least common multiple for positive denominators, including on Python 3.8."""
    result = 1
    for value in values:
        result = result // gcd(result, value) * value
    return result


def up(n, d):
    """Ceiling of n/d for integers with d positive."""
    return -((-n) // d)


def scaled(x):
    """Return integers bracketing Q*x."""
    return floor(Q * x), ceil(Q * x)


def variance(c):
    return (1 - c * c) / c**3


def exact_root(x):
    x = F(x)
    y = F(isqrt(x.numerator), isqrt(x.denominator))
    assert y * y == x
    return y


# Enclose Q*log(x). Range reduction puts x in [1,2] and z=(x-1)/(x+1)
# in [0,1/3]. The remaining series after 40 terms is <= 3*z**81.
@lru_cache(None)
def log_unit(x):
    assert 1 <= x <= 2
    n, d = x.numerator, x.denominator
    a, b = n - d, n + d
    lo, hi = Q * a // b, up(Q * a, b)
    low = high = 0
    for i in range(1, 80, 2):
        low += 2 * lo // i
        high += up(2 * hi, i)
        lo = lo * a * a // (b * b)
        hi = up(hi * a * a, b * b)
    return low, high + 3 * hi


@lru_cache(None)
def log_interval(x):
    x = F(x)
    assert x > 0
    if x < 1:
        lo, hi = log_interval(1 / x)
        return -hi, -lo
    k = x.numerator.bit_length() - x.denominator.bit_length()
    if x < (1 << k):
        k -= 1
    l2, h2 = log_unit(F(2))
    lo, hi = log_unit(x / (1 << k))
    return lo + k * l2, hi + k * h2


def passage_check():
    """Independent first-hit DP with an analytic infinite-time tail."""
    # Cells -2,-1 have constant drift a, 0..3 are a ramp, 4,5 the plateau.
    # A surviving path may move arbitrarily far left. Every mass at step n
    # is stored with denominator 32**n. No spatial truncation is used.
    start, end, limit = -2, 6, 1024

    def drift(i):
        return 4 + max(0, min(4, i))

    a = F(drift(start), 16)
    m, v = 1 / a, variance(a)
    mean = var = frozen_m = frozen_v = F(0)
    for i in range(start, end):
        c = F(drift(i), 16)
        p, q = (1 + c) / 2, (1 - c) / 2
        new_m = (1 + q * m) / p
        new_v = q * v / p + q * (m + new_m)**2
        m, v = new_m, new_v
        mean += m
        var += v
        frozen_m += 1 / c
        frozen_v += variance(c)

    alive = {start: 1}
    first = second = 0
    for n in range(limit):
        survival = sum(alive.values())
        first = 32 * first + survival
        second = 32 * second + (2 * n + 1) * survival
        nxt = {}
        for x, w in alive.items():
            c = drift(x)
            nxt[x - 1] = nxt.get(x - 1, 0) + w * (16 - c)
            if x + 1 < end:
                nxt[x + 1] = nxt.get(x + 1, 0) + w * (16 + c)
        alive = nxt
    m0 = F(first, 32**(limit - 1))
    s0 = F(second, 32**(limit - 1))
    # For the comparison walk of drift 1/4, E[(3/4)**step] = 31/32.
    # Survival through n implies its displacement is < end-start.
    rate = F(31, 32)
    tail = F(4, 3)**(end - start) * rate**limit / (1 - rate)
    tail2 = tail * (2 * limit + 1 + 2 * rate / (1 - rate))
    assert m0 <= mean <= m0 + tail
    assert s0 <= var + mean**2 <= s0 + tail2
    v_lo, v_hi = s0 - (m0 + tail)**2, s0 + tail2 - m0**2
    assert v_lo <= var <= v_hi and v_hi - v_lo < F(1, 10**7)
    assert frozen_m < m0 and frozen_v < v_lo  # failed control
    print("first_hit steps=1024 unbounded_left=1 variance_width<1e-7 "
          "frozen_drift_rejected=1")


def check_edges():
    """Check the two-step comparison on a nonreversible Huber loss."""
    # x=(i,j)/4 and H is the unit-cutoff Huber function.
    # f=(H(x1+1/2)+H(x1+x2)+H(2*x2))/16, smoothness <=7/16.
    eta, dim, T = F(1, 4), 2, 12
    K = 4**dim

    def hub(i):
        return F(i * i, 32) if abs(i) <= 4 else F(abs(i) - 2, 4)

    def dh(i):
        return F(max(-4, min(i, 4)), 4)

    def loss(x):
        i, j = x
        return (hub(i + 2) + hub(i + j) + hub(2 * j)) / 16

    def grad(x):
        i, j = x
        return (dh(i + 2) + dh(i + j)) / 16, (dh(i + j) + 2 * dh(2 * j)) / 16

    @lru_cache(None)
    def kernel(x):
        i, j = x
        u, v = grad(x)
        row = {(i + e, j + t): (1 - e * u) * (1 - t * v) / 4
               for e, t in product((-1, 1), repeat=2)}
        assert sum(row.values()) == 1 and min(row.values()) >= F(1, K)
        assert sum((y[0] - i) * w for y, w in row.items()) == -u
        assert sum((y[1] - j) * w for y, w in row.items()) == -v
        return row

    cycle = [(0, 0), (1, 1), (2, 0), (1, -1), (0, 0)]
    ratio = F(1)
    for x, y in zip(cycle, cycle[1:]):
        ratio *= kernel(x)[y] / kernel(y)[x]
    assert ratio == F(43483, 43493) and ratio != 1

    mu = [{(0, 0): F(1)}]
    for _ in range(T + 2):
        row = {}
        for x, w in mu[-1].items():
            for y, p in kernel(x).items():
                row[y] = row.get(y, 0) + w * p
        assert sum(row.values()) == 1
        mu.append(row)
    assert mu[T].keys().isdisjoint(mu[T + 1])  # wrong parity

    def integrate(t, fn):
        return sum(w * fn(x) for x, w in mu[t].items())

    losses = [integrate(t, loss) for t in range(T + 3)]
    G = [integrate(t, lambda x: sum(v**2 for v in grad(x))) for t in range(T + 2)]
    for j in range(T + 2):
        assert losses[j + 1] <= losses[j] - eta * G[j] + dim * eta**2 / 2
    assert sum(G[:T + 1]) <= (1 + dim) / eta
    assert integrate(T + 2, lambda x: loss(x)**2) <= 10 * dim**2

    # Logs use units of 1/Q. We evaluate both the directed KL and its
    # expansion in entropy and transition log ratios, with outward rounding.
    kl_lo = kl_hi = shift_lo = shift_hi = F(0)
    chi_up = 0
    edges = []
    extra = 0
    for j in range(T + 1):
        pairs = []
        for y, mass in mu[j + 1].items():
            for x, back in kernel(y).items():
                forward = kernel(x)[y]
                A = mu[j].get(x, 0) * forward
                B = mass * back
                assert 0 <= A <= K * B and B > 0
                pairs.append((x, y, A, B))
                chi_up += ceil(Q * (A - B)**2 / B)
                if A == 0:
                    extra += 1
                    continue
                lo, hi = log_interval(A / B)
                kl_lo += A * lo
                kl_hi += A * hi
                lo, hi = log_interval(forward / back)
                shift_lo += A * lo
                shift_hi += A * hi
        assert sum(a for _, _, a, _ in pairs) == sum(b for _, _, _, b in pairs) == 1
        edges.append(pairs)
    assert sum(map(len, edges)) == 4056 and extra == 780
    entropy_lo = entropy_hi = F(0)
    for w in mu[T + 1].values():
        lo, hi = log_interval(1 / w)
        entropy_lo += w * lo
        entropy_hi += w * hi
    assert max(kl_lo, entropy_lo + shift_lo) <= min(kl_hi, entropy_hi + shift_hi)
    assert 0 <= kl_hi - kl_lo < Q >> 70
    assert chi_up <= 2 * K * kl_lo and 0 < kl_lo <= kl_hi <= 12 * dim * Q / eta
    assert shift_hi <= Q * (F(8, 3) * sum(G[:T + 1]) + 2 * dim * (T + 1) * eta)

    def sign_test(x):
        z = mu[T].get(x, 0) - mu[T + 2].get(x, 0)
        return F((z > 0) - (z < 0))

    for test in (loss, sign_test):
        g = {T: {x: test(x) for x in mu[T + 2]}}
        for j in range(T - 1, -3, -1):
            g[j] = {x: sum(w * g[j + 1][y] for y, w in kernel(x).items())
                    for x in mu[j + 2]}
        delta = integrate(T, test) - integrate(T + 2, test)
        assert delta != 0
        full_A = full_B = omitted = F(0)
        moments = []
        jensen = integrate(T, lambda x: (test(x) - g[T - 2][x])**2)
        for j, pairs in enumerate(edges):
            mean_A = mean_B = va = vb = F(0)
            for x, y, A, B in pairs:
                z = g[j][x] - g[j - 1][y]
                mean_A += A * z
                mean_B += B * z
                va += A * z**2
                vb += B * z**2
                if A == 0:
                    omitted += B * z**2
            assert mean_A == delta and mean_B == 0
            assert vb == (integrate(j + 2, lambda x: g[j][x]**2)
                          - integrate(j + 1, lambda x: g[j - 1][x]**2))
            bias = integrate(j, lambda x: (g[j][x] - g[j - 2][x])**2)
            assert bias <= jensen
            assert va == (integrate(j + 1, lambda x: g[j - 1][x]**2)
                          - integrate(j, lambda x: g[j - 2][x]**2) + bias)
            assert va <= K * vb
            moments.append((va, vb, bias))
            full_A += va
            full_B += vb
        end2 = integrate(T + 2, lambda x: test(x)**2)
        assert 0 < omitted <= full_B  # dropping reverse-only edges loses variance
        assert full_B == end2 - integrate(1, lambda x: g[-1][x]**2)
        for s in range(T + 1):
            a, b, err = [sum(col) for col in zip(*moments[s:])]
            assert a - err == (integrate(T + 1, lambda x: g[T - 1][x]**2)
                               - integrate(s, lambda x: g[s - 2][x]**2))
            assert b == end2 - integrate(s + 1, lambda x: g[s - 1][x]**2)
            kl = sum(A * log_interval(A / B)[0] for row in edges[s:]
                     for x, y, A, B in row if A > 0)
            N = T - s + 1
            assert Q * (N * delta)**2 <= 2 * kl * (a + b)
            assert a + b <= 2 * end2 + N * jensen
        assert full_A <= K * end2
        assert Q * ((T + 1) * delta)**2 <= chi_up * full_B <= 2 * K * kl_lo * end2
    print(f"edges d={dim} T={T} cycle={ratio} pairs={sum(map(len, edges))} "
          f"reverse_only={extra} tests=2 KL_width<2^-70")


def check_embedding():
    """Compare a 3D run with its 1D marginal at every step, exactly."""
    R, T = 8, 12

    def slope(i):
        # Grid units 1/R. Ramp at 2..5, plateau 5..7, taper to zero by 11.
        return min(max(1, i - 1), 4, max(0, 11 - i))

    gap = F(sum(slope(i) + slope(i + 1) for i in range(11)), 2 * R**2)
    assert gap == F(51, 128)
    line, space = {0: 1}, {(0, 0, 0): 1}
    for t in range(1, T + 1):
        # The denominators for the two laws are (2R)^t and (8R)^t.
        nl, ns = {}, {}
        for i, mass in line.items():
            for e in (-1, 1):
                nl[i + e] = nl.get(i + e, 0) + mass * (R + e * slope(i))
        for (i, j, k), mass in space.items():
            for e, f, g in product((-1, 1), repeat=3):
                nxt = i + e, j + f, k + g
                ns[nxt] = ns.get(nxt, 0) + mass * (R + e * slope(i))
        line, space = nl, ns
        marginal = {}
        for (i, _, _), mass in space.items():
            marginal[i] = marginal.get(i, 0) + mass
        assert sum(space.values()) == (8 * R)**t
        assert marginal == {i: 4**t * w for i, w in line.items()}
    print(f"embedding d=3 steps={T} exact_marginals={T} gap={gap}")


def moment_brackets(a, b, r, h):
    """Dyadic enclosures for passage moments summed to the ramp end and the midpoint.

    All four input-to-output dependencies are monotone on positive inputs.
    The grid need not hit the desired slope values with a unit-slope ramp.
    """
    delta = (b - a) / r
    U = lcm(a.denominator, b.denominator, delta.denominator)
    A, B, step = int(U * a), int(U * b), int(U * delta)
    assert A + r * step == B
    ml, mh = scaled(1 / a)
    vl, vh = scaled(variance(a))
    sm_lo = sm_hi = sv_lo = sv_hi = 0
    # For the constant part iterate a prefix. As c increases, the passage map
    # decreases in c and increases in both previous moments. Starting at the
    # fixed point for a, the moments decrease to values bounded below by
    # 1/b and V(b). Thus one prefix bounds every subsequent cell rigorously.
    prefix = min(h, 4096 if b >= F(1, 64) else 65536)
    for i in range(r + prefix):
        c = A + i * step if i < r else B
        p, q = U + c, U - c  # numerators with common denominator 2U
        new_ml = (2 * U * Q + q * ml) // p
        new_mh = up(2 * U * Q + q * mh, p)
        vl = (q * vl) // p + q * (ml + new_ml)**2 // (2 * U * Q)
        vh = up(q * vh, p) + up(q * (mh + new_mh)**2, 2 * U * Q)
        ml, mh = new_ml, new_mh
        sm_lo += ml
        sm_hi += mh
        sv_lo += vl
        sv_hi += vh
        if i + 1 == r:
            ramp = tuple(F(x, Q) for x in (sm_lo, sm_hi, sv_lo, sv_hi))
    rest = h - prefix
    total = (F(sm_lo, Q) + rest / b, F(sm_hi + rest * mh, Q),
             F(sv_lo, Q) + rest * variance(b), F(sv_hi + rest * vh, Q))
    return ramp, total


def check_placement(T, R, label):
    """Certify the actual placement, with both roundings and all budgets."""
    eta = F(1, R)
    assert R <= T <= R**2
    a = 1 / (4 * exact_root(T * eta))
    M = min(F(1), R * exact_root(R) / T)
    b = exact_root(M) / 64
    W = exact_root(T) / a
    assert b >= 4 * a and eta <= F(1, 64**4)
    assert W == 4 * T * exact_root(eta) and b**2 * eta * W <= F(1, 1024)
    r = ceil((b - a) / eta)
    h = floor(1 / (8 * b * eta))
    if R == F(193, 3)**4:
        assert h * eta < 1 / (8 * b) and r * eta > b - a
    L = r + h
    delta = (b - a) / r
    assert 0 < delta <= eta and 1 / (16 * b) <= h * eta <= 1 / (8 * b)
    assert L / (T * a) < F(2, 3) and 8 * W / T <= F(1, 128)

    ramp, total = moment_brackets(a, b, r, h)
    log_lo, log_hi = (F(z, Q) for z in log_interval(b / a))
    base = (1 / a**2 - 1 / b**2) / 2
    for j, (ml, mh, vl, vh) in ((0, ramp), (h, total)):
        assert 0 < ml <= mh <= (r + j) / a
        assert 0 < vl <= vh <= (r + j) * variance(a)
        # Certify the integral comparison, using the adverse log endpoint for each inequality.
        assert log_hi / delta + j / b <= ml <= mh <= log_lo / delta + j / b + a**-2
        assert (base - log_lo) / delta + j * variance(b) <= vl
        assert vh <= (base - log_hi) / delta + j * variance(b) + 4 * a**-4
        assert (mh - ml) * 10**8 < ml and (vh - vl) * 10**8 < vl

    ml, mh, vl, vh = total
    N = floor(a * (T - 8 * W - mh))
    assert N == floor(a * (T - 8 * W - ml))
    assert 0 <= N <= T * a
    assert T - 8 * W - 1 / a < N / a + ml <= N / a + mh <= T - 8 * W
    var_lo, var_hi = N * variance(a) + vl, N * variance(a) + vh
    assert 0 < var_lo <= var_hi <= F(5, 3) * W**2
    hit = 1 - var_hi / (16 * W**2)
    room = h * eta - floor(13 * W) * b * eta
    assert room >= 1 / (32 * b)
    stay = 1 - floor(13 * W) * eta**2 / room**2
    assert hit >= F(43, 48) and stay >= 1 - 13 * eta and stay >= F(7, 8)
    joint = hit * stay
    gap = a * N * eta + (a + b) * r * eta / 2 + 2 * b * h * eta + b**2 / 2
    assert 0 < gap < 1 and joint > F(1, 2)
    assert b**2 * joint >= M / (1 << 17)
    assert a**2 * joint >= 1 / (32 * T * eta)

    def bucket(lo, hi):
        k = floor(lo * 10**6)
        assert k == floor(hi * 10**6)
        return k

    print(f"placement {label} T={T} R={R} N={N} r={r} h={h} "
          f"unit_ramp={int(delta == eta)} rounded_halfwidth={int(8*b*h*eta < 1)} "
          f"ramp_var_over_T_ppm={bucket(ramp[2]/T, ramp[3]/T)} "
          f"var_over_W2_ppm={bucket(var_lo/W**2, var_hi/W**2)} "
          f"joint_lower_ppm={floor(joint * 10**6)} gap_upper_ppm={ceil(gap * 10**6)}")


def tilted_path_check():
    """Enumerate paths conditioned on a terminal event, including returns.

    The two-dimensional drift varies with both coordinates. Verify the
    forward and reverse conditional divergences by independent joint tables.
    All logarithms have rational arguments. Intervals use units of 1/Q.
    """
    T, s = 6, 2
    moves = tuple(product((-1, 1), repeat=2))

    def prob(x, e):
        a, b = x
        u = min(16, max(-16, 2 * a + b + 3))
        v = min(16, max(-16, a + b - 2))
        return F((32 - e[0] * u) * (32 - e[1] * v), 64**2)

    def add(d, x, a):
        d[x] = d.get(x, 0) + a

    pairs = [{} for _ in range(T)]
    mass = F(0)
    for path in product(moves, repeat=T):
        x, weight = (0, 0), F(1)
        steps = []
        for e in path:
            weight *= prob(x, e)
            y = (x[0] + e[0], x[1] + e[1])
            steps.append((x, y, e))
            x = y
        if x[0] + 2 * x[1] < 4:
            continue
        mass += weight
        for table, edge in zip(pairs, steps):
            add(table, edge, weight)
    assert 0 < mass < 1
    # L - K - H_t + H_s - expected sum of log ratios.
    terms, forward = [], []
    for j, table in enumerate(pairs):
        mu, nu = {}, {}
        for (x, y, e), w in table.items():
            add(mu, x, w / mass)
            add(nu, y, w / mass)
        assert sum(mu.values()) == sum(nu.values()) == 1
        if j == s:
            terms.extend((p, 1 / p) for p in mu.values())
        for (x, y, e), w in table.items():
            a = w / mass
            p, r = prob(x, e), prob(y, (-e[0], -e[1]))
            forward.append((a, a / (mu[x] * p)))
            if j >= s:
                terms.extend(((a, a / (nu[y] * r)), (-a, a / (mu[x] * p)),
                              (-a, p / r)))
    terms.extend((-p, 1 / p) for p in nu.values())

    def interval(terms):
        lo = hi = F(0)
        for w, x in terms:
            a, b = log_interval(x)
            lo += min(w * a, w * b)
            hi += max(w * a, w * b)
        return lo, hi

    lo, hi = interval(terms)
    assert lo <= 0 <= hi and hi - lo < Q >> 70
    lo, hi = interval(forward)
    a, b = log_interval(1 / mass)
    assert max(lo, a) <= min(hi, b)  # endpoint tilt is Markov
    print("conditioned_path d=2 T=6 entropy_balance_width<2^-70")


def block_check():
    """Certify sufficient timing and cost inequalities without simulating the block."""
    kappa, eps = F(1, 100), F(1, 2**60)
    # Paley-Zygmund with threshold 1/2, then count at least m/32 successes.
    assert (F(1, 2) - 4 * kappa)**2 / 3 >= F(1, 16)
    c0, C0 = kappa / 64, 64
    K = 8 * (2 + C0)
    assert 15 * kappa < 1
    for n, m in [(2**48, 2**86), (2**48, 2**96)]:
        eta = F(1, n)
        assert m >= n and F(1, 16) + F(1, 8) + F(C0, m) <= F(1, 2)
        lo, hi = (F(x, Q) for x in log_interval(1 + n))
        assert (m * lo > n**2) if m == n**2 else (m * hi < n**2)
        # r*eta <= 2 log(n)/kappa + eta. Use the real H without rounding
        # a or b by cancelling H in the upper bound for plateau cost.
        lower_root = isqrt(m * lo.numerator // lo.denominator)
        p_eta = eta + 4 * n / (exact_root(eps) * lower_root)
        q_eta = K + eta + p_eta
        assert p_eta + q_eta + 2 * hi / kappa + eta <= n / 2
        assert eps * eta * hi <= F(1, 4)
        # Costs divided by m*eta. Bound sqrt(ell/m) <= 1.
        intercept = eps * hi / (2 * kappa * n) + 8 * exact_root(eps) + eta * eps * hi / n
        assert 2 * intercept + eps <= c0 / 2  # log(2) >= 1/2
        # (1+q+p)*eta / H <= K + 4 + 8/sqrt(eps)
        late = intercept + eps * hi * (1 + 1 / (2 * kappa) + K + 4 + 8 / exact_root(eps))
        assert late <= c0 * lo / 4
    print("block deterministic_budgets=2 both_sides=1")


def constant_checks():
    # Extremal constants in the estimates, evaluated as exact rationals.
    for d, margin in [(1, 91), (2, 1454)]:
        k = 4**d
        assert k * (k * d * F(112, 81) - k + 1) - d * (k - 1)**2 == F(margin, 81)
    assert 2 + F(8, 3) * (1 + F(17, 32)) + F(17, 8) == F(197, 24)
    assert 1 + F(9, 8) * (1 + F(9, 16) + F(1, 4)) == F(389, 128)
    assert F(197, 24) * F(389, 128) < 25
    assert F(2) + F(8, 3) * 2 + 4 <= 12
    assert 1 + 3 * (1 + F(3, 2) + F(1, 4)) <= 10
    assert 2 * 12 * 10 <= 16**2
    assert F(1, 2) + F(1, 4)**2 / 2 < 1 and F(16, 49) < F(1, 2)
    assert F(1, 32 * 64**2) == F(1, 1 << 17)
    b = F(1, 64)
    assert (1 + b) / 16 + F(1, 2) < F(2, 3)
    assert F(32, 64**2) == F(1, 128)
    assert F(1, 16) + b * (b + 1) + F(1, 4) + b**2 / 2 < 1
    assert F(13, 1024) < F(1, 32) and F(13, 64**4) < F(1, 8)
    assert (1 - F(5, 3 * 4**2)) * F(7, 8) > F(1, 2)
    print("constants upper=1 flat=1 ramp=1 joint=1")


def flat_examples():
    """Small horizons, both stepsize endpoints, and a critical step just below the ramp threshold."""
    for T, R in ((1, 1), (16, 4), (16, 16), (63**6, 63**4)):
        eta = F(1, R)
        a = 1 / (4 * exact_root(T * eta))
        M = min(F(1), R * exact_root(R) / T)
        assert M / 64**2 < (4 * a)**2
        D = 1 / (2 * a)
        assert T * eta * a == 1 / (16 * a)
        assert a * D + a**2 / 2 < 1
        miss = T * eta**2 / (D - T * eta * a)**2
        assert miss == 16 * eta / 49 < F(1, 2)
        assert (1 - miss) * a**2 >= 1 / (32 * T * eta) >= M / (1 << 17)
    print("flat cases=4")


def placements():
    # T and R were chosen for rational a,b,W, with eta=1/R.
    # The rational R tests rounding of both r and h. The second critical
    # run also has nonintegral (b-a)/eta.
    cases = [
        (2**48, 2**24, "s=1/2"),
        (2**40, 2**24, "s=3/5"),
        (65**6, F(193, 3)**4, "s<2/3"),
        (64**6, 64**4, "s=2/3"),
        (65**6, 65**4, "s=2/3"),
        (4096 * 68**4, 68**4, "s>2/3"),
    ]
    for case in cases:
        check_placement(*case)


def timing_control():
    """Evaluate the integral comparison at a large exact power, without iterating over cells."""
    k = 2**256
    T, R = k**6, k**4
    a, b, W = F(1, 4 * k), F(1, 64), 4 * R
    r, h = ceil((b - a) * R), 8 * R
    assert r == (b - a) * R
    lo, hi = (F(z, Q) for z in log_interval(b / a))
    # Incorrect placement that only times the first, constant region.
    bad_N = floor(a * (T - 8 * W))
    delay_lo = bad_N / a + R * lo - T  # at the plateau entrance
    assert delay_lo > 0
    bad_hit_up = (bad_N + r) * variance(a) / delay_lo**2
    assert 0 < bad_hit_up <= F(787, 10**6)
    # Correct placement, bounded analytically even at this horizon.
    mlo = R * lo + h / b
    mhi = R * hi + h / b + a**-2
    nlo = floor(a * (T - 8 * W - mhi))
    nhi = floor(a * (T - 8 * W - mlo))
    assert 0 < nlo <= nhi <= T * a
    base = (a**-2 - b**-2) / 2
    vlo = R * (base - hi)
    vhi = R * (base - lo) + 4 * a**-4
    eps = F(1, 10**12)
    assert 8 - eps < vlo / T <= vhi / T < 8 + eps
    total_lo = nlo * variance(a) + vlo + h * variance(b)
    total_hi = nhi * variance(a) + vhi + h * variance(b)
    assert 1 - eps < total_lo / W**2 <= total_hi / W**2 < 1 + eps
    print(f"analytic s=2/3 T=2^1536 mistimed_hit_upper_ppm={ceil(10**6 * bad_hit_up)} "
          "ramp_var_over_T=8+-1e-12 var_over_W2=1+-1e-12")


def terminal_dp(R, a, b, start, width, expected):
    """Enclose the three illustrative T=4096 examples in the paper.

    All coordinates and slopes here have unit 1/R. Parameters are different
    from the asymptotic witness. Dropped and rounded mass is charged at the
    maximal squared slope, including at the last time in the average.
    """
    T = 4096
    assert 0 < a < b <= R // 2 and 0 < start and 0 < width
    top = start + b - a
    end = top + width + b

    def c(i):
        if i < start:
            return a
        if i < top:
            return a + i - start
        if i < top + width:
            return b
        return max(0, end - i)

    assert c(0) == a and c(end) == 0
    assert all(abs(c(i) - c(i - 1)) <= 1 for i in range(end + 2))
    gap = F(sum(c(i) + c(i + 1) for i in range(end)), 2 * R**2)
    assert gap == F(2 * start * a + 2 * b**2 - a**2 + 2 * b * width, 2 * R**2)
    assert 0 < gap <= 1
    # Kill paths outside the interval. The two exterior entries stay zero.
    pad = 8 * isqrt(T)
    offset, size = pad + 1, end + 2 * pad + 3
    slopes = [c(i - offset) for i in range(size)]
    right = [R + u for u in slopes]
    left = [R - u for u in slopes]
    square = [u * u for u in slopes]
    mass = [0] * size
    mass[offset] = Q
    shift = (2 * R).bit_length() - 1
    assert 2**shift == 2 * R
    cumulative = 0
    for t in range(1, T + 1):
        lower = max(1, offset - t)
        lower += (offset + t - lower) % 2
        upper = min(size - 2, offset + t)
        nxt = [0] * size
        moment = 0
        for i in range(lower, upper + 1, 2):
            w = (mass[i - 1] * right[i - 1] + mass[i + 1] * left[i + 1]) >> shift
            nxt[i] = w
            moment += square[i] * w
        mass = nxt
        cumulative += moment
    missing = Q - sum(mass)
    assert 0 <= missing < Q >> 40
    # Missing mass is nondecreasing. Final missing mass bounds it at all t.
    err = missing * b**2
    last_lo, last_hi = F(moment, Q * R**2), F(moment + err, Q * R**2)
    avg_lo = F(cumulative, T * Q * R**2)
    avg_hi = F(cumulative + T * err, T * Q * R**2)
    assert avg_hi <= gap * R / T + F(T + 1, 2 * R * T)
    for lower, upper, scale, target in (
        (last_lo, last_hi, 10**6, expected[0]),
        (avg_lo, avg_hi, 10**6, expected[1]),
        (last_lo / avg_hi, last_hi / avg_lo, 100, expected[2]),
    ):
        assert target == floor(scale * lower) == floor(scale * upper)
    print(f"forward T={T} R={R} gap={gap} last_ppm={expected[0]} "
          f"avg_ppm={expected[1]} ratio_centi={expected[2]} missing<2^-40")


def schedule_check():
    """Exact predictable trajectories and the travel-time bounds on a ramp."""
    a, b, foot = F(1, 8), F(1, 4), F(1, 16)
    end = foot + b - a

    def c(z):
        return min(b, a + max(0, z - foot))

    def travel(y, h):
        # Integrate 1/c on the two flat pieces and on the intervening ramp.
        v = y + h*c(y)
        flat = (min(v, foot) - min(y, foot))/a
        flat += (max(v, end) - max(y, end))/b
        ratio = c(v) / c(y)
        lo, hi = log_interval(1+h)
        assert h - h*h/2 <= F(lo, Q)
        L, R = log_interval(ratio)
        if ratio == 1+h:
            assert not flat  # Exact equality on the ramp.
        else:
            assert F(hi, Q) <= flat + F(L, Q)
        if ratio == 1:
            assert flat == h  # Exact equality on a flat piece.
        else:
            assert flat + F(R, Q) <= h
        return flat, ratio

    # Cross the foot, stay on the ramp, and cross the top, respectively.
    assert travel(F(3, 64), F(1, 4)) == (F(1, 8), F(9, 8))
    assert travel(F(1, 8), F(1, 4)) == (0, F(5, 4))
    assert travel(F(5, 32), F(1, 4)) == (F(3, 32), F(8, 7))

    mass = mean = second = predicted = F(0)
    for signs in product((-1, 1), repeat=8):
        x = [F(0)]
        steps = []
        prob, noise, radius, variance_sum = F(1), F(0), F(0), F(0)
        for j, e in enumerate(signs):
            h = F(1, 4) if not j or signs[j-1] > 0 else F(1, 8)
            steps.append(h)
            drift = c(x[-1])
            prob *= (1 + e * drift) / 2
            noise += h * (e - drift)
            variance_sum += h**2 * (1 - drift**2)
            radius = max(radius, abs(noise))
            x.append(x[-1] + e * h)
        assert 1 <= sum(steps) <= 2 and sum(h*h for h in steps) <= 1
        low, high = -radius, radius
        for j, h in enumerate(steps):
            for y in (low, high, x[j]):
                travel(y, h)
            low += h * c(low)
            high += h * c(high)
            assert low <= x[j+1] <= high
        mass += prob
        mean += prob * noise
        second += prob * noise**2
        predicted += prob * variance_sum
    assert mass == 1 and mean == 0 and 0 < second == predicted <= 1

    # Both branches of the actual placement for unit gap and square budget.
    delta = F(1, 4096)
    for n, width, rising in [(1, 0, False), (2**20, 3071, True)]:
        H = 1 + width + exact_root(n)
        a2, b2 = delta / n, delta / min(n, H)
        p = 4 / exact_root(a2)
        lr, ur = log_interval(exact_root(b2 / a2))
        slack = n - width - p - F(1, 2)
        if rising:
            assert slack >= F(ur, Q) and b2 > a2
            assert n*a2 + b2*(F(3, 2) + width + 2*p) < 1
        else:
            assert slack < F(lr, Q) and n < 2*(width + p)
            assert n*a2 + 4*exact_root(a2) + a2/2 < 1
    print("schedule T=8 predictable_paths=256 clock=flat,ramp,both_joins placements=2")


def main():
    if not __debug__:
        raise SystemExit("Run without -O so that checks are enabled.")
    constant_checks()
    flat_examples()
    passage_check()
    check_edges()
    check_embedding()
    tilted_path_check()
    block_check()
    schedule_check()
    placements()
    timing_control()
    terminal_dp(64, 4, 11, 201, 289, (20810, 9254, 224))
    terminal_dp(256, 34, 120, 450, 303, (147108, 40531, 362))
    terminal_dp(512, 96, 241, 628, 615, (202774, 55719, 363))
    print("PASS: all finite checks for noisy SignSGD")


if __name__ == "__main__":
    main()
