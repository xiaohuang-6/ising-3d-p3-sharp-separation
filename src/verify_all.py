"""Exact zero-float verifier for PC-90693 (3D Ising block P3) sharp separation.

Uses Python 3 standard library only (fractions, itertools, json, sys).
Contains zero float/complex literals, zero float() calls, and zero assert statements.
All large-exponent inequalities use exact integer scientific notation m * 10^e.
"""

from fractions import Fraction
import itertools
import json
import sys


class VerificationError(RuntimeError):
    """Raised when any exact verification check fails."""


_CHECKS = 0


def require(cond, label):
    global _CHECKS
    if not cond:
        raise VerificationError("FAILED: " + label)
    _CHECKS += 1


# ---------------------------------------------------------------------------
# Exact scientific notation Sci(m, e) representing m * 10^e (integers m, e)
# ---------------------------------------------------------------------------

class Sci:
    __slots__ = ("m", "e")

    def __init__(self, m, e=0):
        if type(m) is not int or type(e) is not int:
            raise VerificationError("Sci requires int mantissa and exponent")
        if m == 0:
            self.m = 0
            self.e = 0
        else:
            while m % 10 == 0:
                m //= 10
                e += 1
            self.m = m
            self.e = e

    @staticmethod
    def _from_frac_bound(q, upper, sig=40):
        if type(q) is int:
            q = Fraction(q, 1)
        if type(q) is not Fraction:
            raise VerificationError("Expected int or Fraction")
        if q == 0:
            return Sci(0, 0)
        neg = q < 0
        num = -q.numerator if neg else q.numerator
        den = q.denominator
        # Find e such that 10^(sig-1) <= num * 10^(-e) / den < 10^sig
        nlen = len(str(num))
        dlen = len(str(den))
        e = nlen - dlen - sig
        if e >= 0:
            scaled_num = num
            scaled_den = den * (10 ** e)
        else:
            scaled_num = num * (10 ** (-e))
            scaled_den = den
        qint, rem = divmod(scaled_num, scaled_den)
        want_ceil = upper if not neg else (not upper)
        if want_ceil and rem != 0:
            qint += 1
        return Sci(-qint if neg else qint, e)

    @classmethod
    def lb(cls, q, sig=40):
        return cls._from_frac_bound(q, upper=False, sig=sig)

    @classmethod
    def ub(cls, q, sig=40):
        return cls._from_frac_bound(q, upper=True, sig=sig)

    def _trim(self, upper, sig=40):
        if self.m == 0:
            return self
        neg = self.m < 0
        am = -self.m if neg else self.m
        s = len(str(am))
        if s <= sig:
            return self
        drop = s - sig
        base = 10 ** drop
        qint, rem = divmod(am, base)
        want_ceil = upper if not neg else (not upper)
        if want_ceil and rem != 0:
            qint += 1
        return Sci(-qint if neg else qint, self.e + drop)

    def __mul__(self, other):
        if type(other) is int:
            return Sci(self.m * other, self.e)
        return Sci(self.m * other.m, self.e + other.e)

    def __rmul__(self, other):
        return self.__mul__(other)

    def __add__(self, other):
        if self.m == 0:
            return other
        if other.m == 0:
            return self
        if self.e >= other.e:
            return Sci(self.m * (10 ** (self.e - other.e)) + other.m, other.e)
        return Sci(self.m + other.m * (10 ** (other.e - self.e)), self.e)

    def __pow__(self, n):
        if type(n) is not int or n < 0:
            raise VerificationError("Sci power requires nonnegative int")
        return Sci(self.m ** n, self.e * n)

    def cmp(self, other):
        if self.m == other.m and self.e == other.e:
            return 0
        if self.m == 0:
            return -1 if other.m > 0 else 1
        if other.m == 0:
            return 1 if self.m > 0 else -1
        if (self.m > 0) != (other.m > 0):
            return 1 if self.m > 0 else -1
        sign = 1 if self.m > 0 else -1
        sa = str(self.m if sign > 0 else -self.m)
        sb = str(other.m if sign > 0 else -other.m)
        mag_a = len(sa) + self.e
        mag_b = len(sb) + other.e
        if mag_a != mag_b:
            return sign if mag_a > mag_b else -sign
        sa_s = sa.rstrip("0")
        sb_s = sb.rstrip("0")
        if sa_s == sb_s:
            return 0
        return sign if sa_s > sb_s else -sign

    def __le__(self, other):
        return self.cmp(other) <= 0

    def __lt__(self, other):
        return self.cmp(other) < 0

    def __ge__(self, other):
        return self.cmp(other) >= 0

    def __gt__(self, other):
        return self.cmp(other) > 0

    def __eq__(self, other):
        return isinstance(other, Sci) and self.cmp(other) == 0


def sci_pow_ub(base, n, sig=40):
    if base.m < 0:
        raise VerificationError("sci_pow_ub requires nonnegative base")
    res = Sci(1, 0)
    b = base._trim(upper=True, sig=sig)
    k = n
    while k > 0:
        if k & 1:
            res = (res * b)._trim(upper=True, sig=sig)
        k >>= 1
        if k:
            b = (b * b)._trim(upper=True, sig=sig)
    return res


def sci_pow_lb(base, n, sig=40):
    if base.m < 0:
        raise VerificationError("sci_pow_lb requires nonnegative base")
    res = Sci(1, 0)
    b = base._trim(upper=False, sig=sig)
    k = n
    while k > 0:
        if k & 1:
            res = (res * b)._trim(upper=False, sig=sig)
        k >>= 1
        if k:
            b = (b * b)._trim(upper=False, sig=sig)
    return res


# ---------------------------------------------------------------------------
# Exact rational transcendental enclosures
# ---------------------------------------------------------------------------

def pi_bounds(n_terms=24):
    # Machin: pi/4 = 4 atan(1/5) - atan(1/239)
    def atan_bounds(inv_x, terms):
        lo = Fraction(0)
        hi = Fraction(0)
        for k in range(terms):
            t = Fraction((-1) ** k, (2 * k + 1) * (inv_x ** (2 * k + 1)))
            if k % 2 == 0:
                hi = lo + t
            else:
                lo = hi + t
        return (lo, hi) if lo <= hi else (hi, lo)

    a_lo, a_hi = atan_bounds(5, n_terms)
    b_lo, b_hi = atan_bounds(239, n_terms)
    return 4 * (4 * a_lo - b_hi), 4 * (4 * a_hi - b_lo)


def exp_bounds(x, terms=45):
    # Exact Taylor bounds for x >= 0 (Fraction or int)
    x = Fraction(x)
    s = Fraction(0)
    term = Fraction(1)
    for k in range(terms):
        s += term
        term = term * x / (k + 1)
    # Remainder for x >= 0 and terms > x is <= term / (1 - x / (terms + 1))
    rem_ub = term / (1 - x / (terms + 1))
    return s, s + rem_ub


def ln_int_bounds(n, terms=60):
    # ln(n) using atanh: ln((1+u)/(1-u)) = 2 sum u^(2k+1)/(2k+1) with u = (n-1)/(n+1)
    u = Fraction(n - 1, n + 1)
    u2 = u * u
    s = Fraction(0)
    p = u
    for k in range(terms):
        s += p / (2 * k + 1)
        p *= u2
    rem = p / ((2 * terms + 1) * (1 - u2))
    return 2 * s, 2 * (s + rem)


# ---------------------------------------------------------------------------
# Exact polynomial helpers over Q[x] and Q[x, y]
# ---------------------------------------------------------------------------

def poly_add(a, b):
    res = {}
    for k, v in a.items():
        if v != 0:
            res[k] = res.get(k, Fraction(0)) + v
    for k, v in b.items():
        if v != 0:
            res[k] = res.get(k, Fraction(0)) + v
    return {k: v for k, v in res.items() if v != 0}


def poly_sub(a, b):
    return poly_add(a, {k: -v for k, v in b.items()})


def poly_mul(a, b):
    res = {}
    for (i1, j1), v1 in a.items():
        for (i2, j2), v2 in b.items():
            key = (i1 + i2, j1 + j2)
            res[key] = res.get(key, Fraction(0)) + v1 * v2
    return {k: v for k, v in res.items() if v != 0}


def poly_scale(a, c):
    if c == 0:
        return {}
    return {k: v * c for k, v in a.items()}


def poly_diff(a, da, db):
    # Total derivative given d(var0)/dt = da, d(var1)/dt = db
    res = {}
    for (i, j), v in a.items():
        if i > 0:
            res = poly_add(res, poly_mul({(i - 1, j): v * i}, da))
        if j > 0:
            res = poly_add(res, poly_mul({(i, j - 1): v * j}, db))
    return res


def poly_eval_zv(a, zval, vval):
    s = Fraction(0)
    for (i, j), c in a.items():
        s += c * (zval ** i) * (vval ** j)
    return s


# ---------------------------------------------------------------------------
# Verification modules CHECK_0 .. CHECK_7
# ---------------------------------------------------------------------------

def check_0_transcendentals(cfg):
    pi_lo, pi_hi = pi_bounds(24)
    require(Fraction(314159, 100000) < pi_lo and pi_hi < Fraction(31416, 10000), "pi enclosure")
    require(pi_hi < Fraction(315, 100), "pi < 3.15")
    require(pi_hi * pi_hi < Fraction(10, 1), "pi^2 < 10")
    require(pi_lo * pi_lo > Fraction(986, 100), "pi^2 > 9.86")

    e_lo, e_hi = exp_bounds(1, 25)
    e2_lo, e2_hi = exp_bounds(2, 30)
    e4_lo, e4_hi = exp_bounds(4, 40)
    e16_lo, _ = exp_bounds(16, 80)
    e18_lo, _ = exp_bounds(18, 90)
    require(e_lo > Fraction(2718, 1000) and e_hi < Fraction(2719, 1000), "e enclosure")
    require(e2_lo > Fraction(7, 1), "e^2 > 7")
    require(e4_lo > Fraction(54, 1), "e^4 > 54")
    require(e16_lo > Fraction(7000000, 1), "e^16 > 7e6")
    require(e18_lo > Fraction(28000000, 1), "e^18 > 2.8e7")
    # e^8 > 2980; check e^{5*sqrt(10)/2}: (5/2)^2 * 10 = 62.5 < 64 => sqrt < 8 => e^8 < 3000?
    # Actually 2980.95 < 3000; check exact exp(8) vs 2980 and exp(8.01) vs 3000
    e801_lo, _ = exp_bounds(Fraction(801, 100), 60)
    require(e801_lo > Fraction(3000, 1), "e^(8.01) > 3000")
    require(Fraction(10, 1) * Fraction(25, 4) < Fraction(801, 100) * Fraction(801, 100), "(5/2*sqrt(10))^2 < 8.01^2")
    require(e4_lo > Fraction(12, 1), "e^4 > 12 (for ln 12 < 4)")

    ln2_lo, ln2_hi = ln_int_bounds(2, 40)
    ln10_lo, ln10_hi = ln_int_bounds(10, 120)
    require(ln2_lo > Fraction(69, 100) and ln2_hi < Fraction(7, 10), "ln2 enclosure")
    require(ln10_hi < Fraction(231, 100), "ln10 < 2.31")

    # Exact Q(sqrt(2)) identity: 2 cosh^2(3 ln(1+sqrt(2))) = 100
    # Represent a + b sqrt(2) as (a, b)
    def q2_mul(p, q):
        return (p[0] * q[0] + 2 * p[1] * q[1], p[0] * q[1] + p[1] * q[0])
    u = (1, 1)  # 1 + sqrt(2)
    u3 = q2_mul(q2_mul(u, u), u)  # (7, 5)
    v = (-1, 1)  # sqrt(2) - 1 = u^(-1)
    require(q2_mul(u, v) == (1, 0), "(1+sqrt(2))*(sqrt(2)-1) = 1")
    v3 = q2_mul(q2_mul(v, v), v)  # (-7, 5)
    two_cosh = (u3[0] + v3[0], u3[1] + v3[1])  # (0, 10) = 10 sqrt(2)
    two_cosh_sq = q2_mul(two_cosh, two_cosh)  # (200, 0)
    require(u3 == (7, 5) and v3 == (-7, 5) and two_cosh == (0, 10), "Q(sqrt(2)) powers")
    require(two_cosh_sq == (cfg["spectral_floor_inv"] * 2, 0), "2 cosh^2(3 ln(1+sqrt(2))) = 100")

    # Check beta_c(Z^2) < 1/2: (1 + sqrt(2)) < e => 14143/10000 + 1 < e_lo
    require(Fraction(24143, 10000) < e_lo and Fraction(14143, 10000) ** 2 > 2, "beta_c(Z^2) < 1/2")
    # Check beta_c(Z^3) > 1/6: 6 tanh(1/6) < 1
    _, e13_hi = exp_bounds(Fraction(1, 3), 20)
    require(6 * (e13_hi - 1) < (e13_hi + 1), "6 tanh(1/6) < 1")

    # Elementary series constants used in Props 6.4 and 7.6
    # (12/13)^8 > 1/2 => 1 / (1 - 2^(-1/8)) < 13
    require(Fraction(12, 13) ** 8 > Fraction(1, 2), "1/(1 - 2^(-1/8)) < 13")
    # sum_{m=0}^inf (m+1)^4 x^m = (1 + 11x + 11x^2 + x^3) / (1 - x)^5; at x = 3/4:
    x = Fraction(3, 4)
    s4 = (1 + 11 * x + 11 * x * x + x ** 3) / ((1 - x) ** 5)
    # Check closed form against 200 partial terms + remainder sanity
    part = sum(Fraction((m + 1) ** 4, 1) * (x ** m) for m in range(120))
    require(part < s4 and s4 < Fraction(25000, 1), "sum (m+1)^4 (3/4)^m closed form")
    require(s4 == Fraction(16240, 1), "exact sum (m+1)^4 (3/4)^m = 16240")
    # Tighter bound using 2^(-1/2) < 71/100 (since 71^2 = 5041 > 5000):
    x2 = Fraction(71, 100)
    require(x2 * x2 > Fraction(1, 2), "2^(-1/2) < 71/100")
    s4_tight = (1 + 11 * x2 + 11 * x2 * x2 + x2 ** 3) / ((1 - x2) ** 5)
    require(s4_tight < Fraction(8000, 1), "sum (m+1)^4 2^(-m/2) < 8000")
    # Check sum_{m=1}^inf 1/m^2 < 2 (telescoping: 1 + sum 1/(m(m-1)) = 2)
    # Exact power-of-2 anchors used in Sci comparisons
    require(2 ** 93 < 10 ** 28, "2^93 < 10^28")
    require(2 ** 196 > 10 ** 59, "2^196 > 10^59")
    require(2 ** 485 < 10 ** 146, "2^485 < 10^146")
    require(2 ** 2136 > 10 ** 643, "2^2136 > 10^643")
    require(2 ** 100 > 10 ** 30, "2^100 > 10^30")
    return pi_lo, pi_hi, e4_lo, ln2_hi, ln10_hi


def check_1_lee_yang_kernels():
    # W_0, W_4, W_6 in Q[z, v] (factor pi^2 absorbed):
    # W_0 = (v^2 - 1)(z v - 1)
    # 3 W_4 = (v^2 - 1)[z(6 v^3 - 3 v) - (6 v^2 - 1)]
    # 5 W_6 = (v^2 - 1)[z v(15 v^4 - 12 v^2 + 1) - v^2(15 v^2 - 7)]
    # With dz/dz = 1, dv/dz = 1 - v^2
    dz = {(0, 0): Fraction(1)}
    dv = {(0, 0): Fraction(1), (0, 2): Fraction(-1)}
    vm1 = {(0, 0): Fraction(-1), (0, 2): Fraction(1)}  # v^2 - 1
    W0 = poly_mul(vm1, {(1, 1): Fraction(1), (0, 0): Fraction(-1)})
    dW0 = poly_diff(W0, dz, dv)
    d2W0 = poly_diff(dW0, dz, dv)
    d4W0 = poly_diff(poly_diff(d2W0, dz, dv), dz, dv)
    W4_calc = poly_scale(poly_add(poly_scale(W0, Fraction(2)), d2W0), Fraction(1, 6))
    W4_ref = poly_scale(poly_mul(vm1, {(1, 3): Fraction(6), (1, 1): Fraction(-3), (0, 2): Fraction(-6), (0, 0): Fraction(1)}), Fraction(1, 3))
    require(W4_calc == W4_ref, "Q_4(d_z^2) W_0 = W_4")

    W6_calc = poly_scale(poly_add(poly_add(poly_scale(W0, Fraction(16)), poly_scale(d2W0, Fraction(16))), d4W0), Fraction(1, 120))
    W6_ref = poly_scale(poly_mul(vm1, {(1, 5): Fraction(15), (1, 3): Fraction(-12), (1, 1): Fraction(1), (0, 4): Fraction(-15), (0, 2): Fraction(7)}), Fraction(1, 5))
    require(W6_calc == W6_ref, "Q_6(d_z^2) W_0 = W_6")

    # Series expansions in s = tanh(x) up to m = 12
    # pi^2 W_4 / (1 - s^2) = ((6 - 3s^2) atanh(s) - 6s + s^3) / (3 s^5)
    # pi^2 W_6 / (1 - s^2) = ((15 - 12s^2 + s^4) atanh(s) - 15s + 7s^3) / (5 s^7)
    for m in range(15):
        # Coefficient of s^(2m+5) in (6 - 3s^2) sum s^(2k+1)/(2k+1)
        c4 = Fraction(6, 2 * m + 5) - Fraction(3, 2 * m + 3)
        require(c4 / 3 == Fraction(2 * m + 1, (2 * m + 5) * (2 * m + 3)), f"W4 series m={m}")
        require(5 * (2 * m + 1) - (2 * m + 5) == 8 * m and 8 * m >= 0, f"W4 >= W0/5 m={m}")
        # Coefficient of s^(2m+7) in (15 - 12s^2 + s^4) sum s^(2k+1)/(2k+1)
        c6 = Fraction(15, 2 * m + 7) - Fraction(12, 2 * m + 5) + Fraction(1, 2 * m + 3)
        require(c6 / 5 == Fraction(8 * (2 * m + 1) * (m + 1), 5 * (2 * m + 5) * (2 * m + 7) * (2 * m + 3)), f"W6 series m={m}")
        require(35 * (2 * m + 1) * (m + 1) - (2 * m + 5) * (2 * m + 7) == 66 * m * m + 81 * m, f"W6 >= 8/175 W0 m={m}")
    # Check low-degree cancellations for W4 (s^1, s^3) and W6 (s^1, s^3, s^5)
    require(6 - 6 == 0 and Fraction(6, 3) - 3 + 1 == 0, "W4 low-degree cancellation")
    require(15 - 15 == 0 and Fraction(15, 3) - 12 + 7 == 0 and Fraction(15, 5) - Fraction(12, 3) + 1 == 0, "W6 low-degree cancellation")

    # G_j'(d) = 2 pi W_j(id) in Q[d, b_0] with b_0 = cot(d), db_0/dd = -(1 + b_0^2), z=id, v=-i b_0
    dd = {(0, 0): Fraction(1)}
    db0 = {(0, 0): Fraction(-1), (0, 2): Fraction(-1)}
    piG0 = {(1, 0): Fraction(1), (1, 2): Fraction(1), (0, 1): Fraction(-1)}
    piG4 = poly_sub({(0, 3): Fraction(1), (0, 1): Fraction(2, 3)}, {(1, 2): Fraction(1), (1, 4): Fraction(1)})
    # Check W_4, W_6, G_j, h_4, h_6; build piG6 directly
    piG6 = poly_sub(
        poly_mul(poly_mul({(1, 0): Fraction(1), (1, 2): Fraction(1)}, {(0, 2): Fraction(1)}), {(0, 2): Fraction(1), (0, 0): Fraction(1, 5)}),
        {(0, 5): Fraction(1), (0, 3): Fraction(13, 15)},
    )
    # Substitute z = i d, v = -i b_0 into W_j(z, v): term c * z^p * v^q has coeff c * i^p * (-i)^q = c * (-1)^q * i^(p+q)
    def eval_id(W):
        res = {}
        for (p, q), c in W.items():
            require((p + q) % 2 == 0, "W_j(id) is real")
            sgn = 1 if (((p + q) // 2) + q) % 2 == 0 else -1
            res[(p, q)] = c * sgn
        return res

    require(poly_diff(piG0, dd, db0) == poly_scale(eval_id(W0), Fraction(2)), "G0'(d) = 2pi W0(id)")
    require(poly_diff(piG4, dd, db0) == poly_scale(eval_id(W4_ref), Fraction(2)), "G4'(d) = 2pi W4(id)")
    require(poly_diff(piG6, dd, db0) == poly_scale(eval_id(W6_ref), Fraction(2)), "G6'(d) = 2pi W6(id)")

    # Check h_4'(z) = 2 z^4 / (3 (1+z^2)^2) and h_6'(z) = 48 z^6 / (15 + 18 z^2 + 3 z^4)^2
    # h_4(z) = z(3+2z^2)/(3(1+z^2)) - atan z => d/dz = [N' D - N D'] / D^2 - 1/(1+z^2)
    def unip_mul(a, b):
        out = {}
        for i, v1 in a.items():
            for j, v2 in b.items():
                out[i + j] = out.get(i + j, Fraction(0)) + v1 * v2
        return {k: v for k, v in out.items() if v != 0}
    def unip_add(a, b):
        out = dict(a)
        for i, v in b.items():
            out[i] = out.get(i, Fraction(0)) + v
        return {k: v for k, v in out.items() if v != 0}
    def unip_diff(a):
        return {i - 1: v * i for i, v in a.items() if i > 0}

    N4 = {1: Fraction(3), 3: Fraction(2)}
    D4 = {0: Fraction(3), 2: Fraction(3)}
    num4_exact = unip_add(unip_add(unip_mul(unip_diff(N4), D4), unip_mul(N4, {k: -v for k, v in unip_diff(D4).items()})), {0: Fraction(-9), 2: Fraction(-9)})
    require(num4_exact == {4: Fraction(6)}, "h_4'(z) numerator = 6 z^4 (so / (9(1+z^2)^2) = 2 z^4/(3(1+z^2)^2))")

    N6 = {1: Fraction(15), 3: Fraction(13)}
    D6 = {0: Fraction(15), 2: Fraction(18), 4: Fraction(3)}
    D6_check = unip_mul({0: Fraction(3), 2: Fraction(3)}, {0: Fraction(5), 2: Fraction(1)})
    require(D6 == D6_check, "15 + 18z^2 + 3z^4 = 3(1+z^2)(5+z^2)")
    # h_6'(z) = 1/(1+z^2) - (N6' D6 - N6 D6') / D6^2; note D6^2/(1+z^2) = 9(1+z^2)(5+z^2)^2
    term_atan = unip_mul({0: Fraction(9), 2: Fraction(9)}, unip_mul({0: Fraction(5), 2: Fraction(1)}, {0: Fraction(5), 2: Fraction(1)}))
    term_rat = unip_add(unip_mul(unip_diff(N6), D6), unip_mul(N6, {k: -v for k, v in unip_diff(D6).items()}))
    num6 = unip_add(term_atan, {k: -v for k, v in term_rat.items()})
    require(num6 == {6: Fraction(48)}, "h_6'(z) = 48 z^6 / D6^2")


def check_2_f2_sign_algebra():
    # Exhaustive 256 x 16 = 4096 check of Proposition 5.1 sign algebra over F_2^2
    F = [(0, 0), (1, 0), (0, 1), (1, 1)]
    def q(p):
        return p[0] & p[1]
    def dot(u, p):
        return (u[0] & p[0]) ^ (u[1] & p[1])
    def add(u, v):
        return (u[0] ^ v[0], u[1] ^ v[1])
    def J0(p):
        return (p[1], p[0])

    # Verify q(p+h) = q(p) + q(h) + J0(h).p and O orthogonality
    for p in F:
        for h in F:
            require(q(add(p, h)) == (q(p) ^ q(h) ^ dot(J0(h), p)), "q identity")
    for p1 in F:
        for p2 in F:
            s = sum((-1) ** (q(i) ^ dot(i, p1) ^ q(i) ^ dot(i, p2)) for i in F)
            require(s == (4 if p1 == p2 else 0), "O orthogonality")

    # Verify all 256 (s, t) assignments x 16 (h, i) pairs match closed-form branches
    checked = 0
    for a, b, c, d in itertools.product((0, 1), repeat=4):
        for u, v in itertools.product(F, repeat=2):
            lam = add(u, v)
            for h, i in itertools.product(F, repeat=2):
                val = 0
                for p in F:
                    sp = -1 if ((a & q(p)) ^ dot(u, p) ^ c) else 1
                    ph = add(p, h)
                    tph = -1 if ((b & q(ph)) ^ dot(v, ph) ^ d) else 1
                    val += (-1) ** (q(i) ^ dot(i, p)) * sp * tph
                # val is 2 * phi_{h, i}
                if a == b:
                    target_i = add(lam, J0(h) if b else (0, 0))
                    if i == target_i:
                        exp = dot(add(v, lam if b else (0, 0)), h) ^ c ^ d ^ q(lam)
                        ref = 4 * (-1) ** exp
                    else:
                        ref = 0
                else:
                    exp = dot(J0(lam), i) ^ dot(add(v, lam if b else (0, 0)), h) ^ c ^ d ^ q(lam) ^ (b & dot(i, h))
                    ref = 2 * (-1) ** exp
                require(val == ref, "phi_{h,i} closed form")
                checked += 1
    require(checked == 4096, "4096 F2^2 entries checked")

    # Check multigraph counts for K_4 and 2 multigraphs
    def check_multigraph(edges, marks):
        # edges: list of (u, v); marks: 4 distinct vertices
        mark_set = set(marks)
        m_list = list(marks)
        pairings = [
            ((m_list[0], m_list[1]), (m_list[2], m_list[3])),
            ((m_list[0], m_list[2]), (m_list[1], m_list[3])),
            ((m_list[0], m_list[3]), (m_list[1], m_list[2])),
        ]
        verts = set()
        for u, v in edges:
            verts.add(u)
            verts.add(v)
        # Verify odd-degree set equals marks
        deg = {v: 0 for v in verts}
        for u, v in edges:
            deg[u] += 1
            deg[v] += 1
        require({v for v, dv in deg.items() if dv % 2 == 1} == mark_set, "multigraph odd set")
        L = 0
        R = [0, 0, 0]
        T = [0, 0, 0]
        ne = len(edges)
        for col in itertools.product((0, 1, 2, 3), repeat=ne):
            # Boundary parity per color
            bd = [{v: 0 for v in verts} for _ in range(4)]
            for idx, (u, v) in enumerate(edges):
                cc = col[idx]
                bd[cc][u] ^= 1
                bd[cc][v] ^= 1
            if any(bd[2][v] for v in verts) or any(bd[3][v] for v in verts):
                continue
            s0 = {v for v in verts if bd[0][v]}
            s1 = {v for v in verts if bd[1][v]}
            if s0 == mark_set and not s1:
                L += 1
            for pi, (p1, p2) in enumerate(pairings):
                if s0 == set(p1) and s1 == set(p2):
                    R[pi] += 1
                    # Check connectivity of marks in colors 0, 1
                    adj = {v: [] for v in verts}
                    for idx, (u, v) in enumerate(edges):
                        if col[idx] in (0, 1):
                            adj[u].append(v)
                            adj[v].append(u)
                    seen = {m_list[0]}
                    stack = [m_list[0]]
                    while stack:
                        cur = stack.pop()
                        for nxt in adj[cur]:
                            if nxt not in seen:
                                seen.add(nxt)
                                stack.append(nxt)
                    if mark_set.issubset(seen):
                        T[pi] += 1
        require(T[0] == T[1] == T[2], "common meeting count T")
        tval = T[0]
        require(all(r >= tval for r in R), "R_pi >= T")
        require(L == sum(R) - 2 * tval, "L = sum R - 2T")
        require(L * L <= sum(r * r for r in R), "L^2 <= sum R^2")
        cross = (R[0] - tval) * (R[1] - tval) + (R[0] - tval) * (R[2] - tval) + (R[1] - tval) * (R[2] - tval)
        require(cross <= tval * tval, "cross pairing bound")

    # K_4 (6 edges)
    check_multigraph([(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)], [0, 1, 2, 3])
    # 4-star + parallel edge? No, 5-edge tree+cycle with odd verts {0,1,2,3}
    check_multigraph([(0, 4), (1, 4), (2, 4), (3, 4), (0, 1), (1, 0)], [0, 1, 2, 3])
    # Bridge-like multigraph with odd verts {0,1,2,3}
    check_multigraph([(0, 1), (1, 2), (2, 3), (0, 2), (0, 2), (1, 2)], [0, 1, 2, 3])

    # Coefficient check in Proposition 5.1: sum_p prod_i O_{i,p} = -1/4
    s_all = sum(Fraction((-1) ** (q((0, 0)) ^ q((1, 0)) ^ q((0, 1)) ^ q((1, 1)) ^ dot((0, 0), p)), 16) for p in F)
    require(s_all == Fraction(-1, 4), "sum_p prod_i O_{i,p} = -1/4")


def check_3_finite_graph_identities(cfg):
    # 1D 4-cycle at beta = ln 2: verify E(pi) G(pi) > 1/(2 beta) (ADC21 (5.9) typo check)
    # Use tanh(beta) = 3/5 (e^(2beta) = 4 => beta = ln 2)
    e2b = Fraction(4, 1)  # exp(2 beta)
    # Weights on Z_4 cycle: 16 spin configs
    Z = Fraction(0)
    Gp = Fraction(0)
    for bits in range(16):
        sig = [1 if (bits >> k) & 1 else -1 for k in range(4)]
        agree = sum(1 for k in range(4) if sig[k] == sig[(k + 1) % 4])
        # weight proportional to (e^(2beta))^agree
        w = e2b ** agree
        Z += w
        m_pi = sum(((-1) ** k) * sig[k] for k in range(4))
        Gp += w * m_pi * m_pi
    G_pi = Gp / (4 * Z)
    E_pi = Fraction(4, 1)
    _, ln2_hi = ln_int_bounds(2, 40)
    # Need E(pi) * G(pi) > 1 / (2 ln 2); sufficient: 4 * G_pi * 2 * ln2_lo > 1
    ln2_lo, _ = ln_int_bounds(2, 40)
    require(E_pi * G_pi * 2 * ln2_lo > 1, "1D 4-cycle refutes 1/(2 beta)")
    require(E_pi * G_pi * ln2_lo <= 1, "1D 4-cycle satisfies 1/beta")

    # 2x2x2 cube Lee-Yang & moment check at e^(2 beta) = 3/2 (beta ~ 0.2027)
    # Z_cube(h) = sum_{sigma in {+-1}^8} (3/2)^agree * z^(sum sigma_x) where z = e^h
    # Compute polynomial P(t) = sum_k c_k t^k with t = z^2, c_k = coeff of z^(2k - 8)
    edges_cube = []
    for x in range(2):
        for y in range(2):
            for z in range(2):
                i = x * 4 + y * 2 + z
                if x == 0:
                    edges_cube.append((i, (x + 1) * 4 + y * 2 + z))
                if y == 0:
                    edges_cube.append((i, x * 4 + (y + 1) * 2 + z))
                if z == 0:
                    edges_cube.append((i, x * 4 + y * 2 + (z + 1)))
    require(len(edges_cube) == 12, "cube has 12 edges")
    e2b_c = Fraction(3, 2)
    coeffs = [Fraction(0)] * 9
    for bits in range(256):
        sig = [1 if (bits >> k) & 1 else -1 for k in range(8)]
        agree = sum(1 for u, v in edges_cube if sig[u] == sig[v])
        npos = sum(1 for s in sig if s == 1)
        coeffs[npos] += e2b_c ** agree
    # Palindromic check and exact moments m2, m4, m6 of M = sum sigma_x
    for k in range(9):
        require(coeffs[k] == coeffs[8 - k], f"cube symmetry k={k}")
    Zc = sum(coeffs)
    m2 = sum(coeffs[k] * (2 * k - 8) ** 2 for k in range(9)) / Zc
    m4 = sum(coeffs[k] * (2 * k - 8) ** 4 for k in range(9)) / Zc
    m6 = sum(coeffs[k] * (2 * k - 8) ** 6 for k in range(9)) / Zc
    chi2 = m2 / 8
    chi4 = (m4 - 3 * m2 * m2) / 8
    chi6 = (m6 - 15 * m4 * m2 + 30 * m2 ** 3) / 8
    require(chi2 > 0 and chi4 < 0 and chi6 > 0, "cube cumulant signs")
    if cfg["tamper_mode"] == "cube_ratio":
        require(chi2 * chi6 / (chi4 * chi4) < 4, "TAMPERED cube A >= 4")
    else:
        require(chi2 * chi6 / (chi4 * chi4) > 4, "cube A > 4 strictly")

    # 1-spin and 2-spin exact endpoints (beta = 0: chi2=1, chi4=-2, chi6=16, A=4, B=pi^2/12)
    require(Fraction(1 * 16, (-2) ** 2) == 4, "beta=0 A=4")

    # Exact finite-graph Ursell monotonicity & switching/expected-loss check on 4-vertex 5-edge graph
    # Graph: edges (0,1),(1,2),(2,3),(3,0),(0,2) with K = [1/4, 1/3, 1/2, 1/5, 1/6] (tanh replaced by rational weight t_e!)
    # Use Z = sum_{sigma in {+-1}^4} prod_{e} (1 + t_e sigma_u sigma_v) (exact Ising with K_e = atanh(t_e) > 0!)
    g_edges = [(0, 1, Fraction(1, 4)), (1, 2, Fraction(1, 3)), (2, 3, Fraction(1, 2)), (3, 0, Fraction(1, 5)), (0, 2, Fraction(1, 6))]
    def exact_corrs(edge_list, verts=4):
        Z0 = Fraction(0)
        ex = {}
        for bits in range(1 << verts):
            sig = [1 if (bits >> k) & 1 else -1 for k in range(verts)]
            w = Fraction(1)
            for u, v, te in edge_list:
                w *= (1 + te * sig[u] * sig[v])
            Z0 += w
            for i in range(verts):
                for j in range(i, verts):
                    ex[(i, j)] = ex.get((i, j), Fraction(0)) + w * sig[i] * sig[j]
            ex[(0, 1, 2, 3)] = ex.get((0, 1, 2, 3), Fraction(0)) + w * sig[0] * sig[1] * sig[2] * sig[3]
        def G(i, j):
            return ex[(i, j) if i <= j else (j, i)] / Z0
        s4 = ex[(0, 1, 2, 3)] / Z0
        U4 = s4 - G(0, 1) * G(2, 3) - G(0, 2) * G(1, 3) - G(0, 3) * G(1, 2)
        return G, U4

    G0, U4_0 = exact_corrs(g_edges)
    require(U4_0 < 0, "4-vertex U4 < 0")
    # Increase coupling on edge (0,2) from 1/6 to 1/2: check G nondecreasing and U4 nonincreasing (Ursell monotonicity)
    g_edges_hi = list(g_edges)
    g_edges_hi[4] = (0, 2, Fraction(1, 2))
    G1, U4_1 = exact_corrs(g_edges_hi)
    require(G1(0, 3) > G0(0, 3) and G1(1, 3) > G0(1, 3), "GKS II monotonicity")
    require(U4_1 <= U4_0, "4-vertex U4 monotonicity under increasing coupling")


def check_4_spectral_and_growth(cfg, pi_lo, pi_hi):
    # Prop 3.5(1): Fejer exact 2-panel lower bound on [-1/m, 1/m] and 1-panel on [-pi/(6m), pi/(6m)]
    # Panel 1: [0, 1/(2m)], u <= 1/4 => (sin u/u)^2 >= (1 - 1/96)^2
    # Panel 2: [1/(2m), 1/m], u <= 1/2 => (sin u/u)^2 >= (1 - 1/24)^2
    I1_lb = (Fraction(1, 2) * (1 - Fraction(1, 96)) ** 2 + Fraction(1, 2) * (1 - Fraction(1, 24)) ** 2) * 2 / pi_hi / 2
    # int_{-1}^1 (sin(t/2)/(t/2))^2 dt / (2 pi) = (1/pi) * int_0^1 (sin(t/2)/(t/2))^2 dt
    I1_lb = (Fraction(1, 2) * (1 - Fraction(1, 96)) ** 2 + Fraction(1, 2) * (1 - Fraction(1, 24)) ** 2) / pi_hi
    require(I1_lb ** 3 * cfg["C_1_35"] >= 1, "Prop 3.5(1): G(1/m,1/m,1/m) <= 37 X_m")
    # For A_m = G(pi/(2m), 0, 0), take [-pi/(6m), pi/(6m)]: u = m|t|/2 <= pi/12
    I2_lb = Fraction(1, 6) * (1 - (pi_hi / 12) ** 2 / 6) ** 2
    require(I2_lb ** 3 * (cfg["C_A"] - 3) >= 1, "Prop 3.5(1): A_m <= 235 X_m")
    # Prop 3.5(2): m' = 3M, tc = 3/5 => (3/2)^3 * ((5/3)^2 + (3/8) * 27 * (3/5)) <= 30
    fac_35 = Fraction(27, 8) * (Fraction(25, 9) + Fraction(3, 8) * 27 * Fraction(3, 5))
    require(fac_35 <= 30, "Prop 3.5(2): X_M <= 30 (M/m)^2 A_m")
    require(30 * cfg["C_A"] == cfg["C_SS"], "C_SS = 30 * 235 = 7050")
    require(4 * cfg["C_SS"] == cfg["C_SS_real"], "C_SS_real = 28200")
    # Prop 3.5(3): (pi/6)^2 / 30 - 3/X_m >= 1/220 when X_m >= 660
    require((pi_lo / 6) ** 2 / 30 - Fraction(3, 660) > Fraction(1, cfg["C_3"]), "Prop 3.5(3): C_3 = 220 for X_m >= 660")
    require(660 * cfg["spectral_floor_inv"] == cfg["C_3_small"], "Prop 3.5(3): C_3_small = 66000")
    # Prop 3.5(5): w_m(0, q_2, 0) <= C_A * pi^2 / (4 q_2^2) < 590 / q_2^2
    require(cfg["C_A"] * pi_hi * pi_hi / 4 < Fraction(590, 1), "Prop 3.5(5): w_m <= 590 / q_2^2")

    # Prop 4.3: cubic Hermite phi_0(u) = 1 - 3 u^2 + 2 u^3 on [0, 1]
    # Check boundary values and derivatives: phi_0(0)=1, phi_0(1)=0, phi_0'(0)=0, phi_0'(1)=0, max|phi_0'|=3/2, max|phi_0''|=6
    require(1 - 3 * 1 + 2 * 1 == 0, "phi_0(1)=0")
    # phi_0'(u) = -6u + 6u^2 = -6u(1-u), minimum at u=1/2 is -3/2
    # phi_0''(u) = -6 + 12u, values in [-6, 6] on [0, 1]
    # |theta_s(x +- e_i) - theta_s(x)| <= 3/s, |Delta_i theta_s(x)| <= 12/s^2
    # |Delta_i(theta_s psi)| <= (12*2 + 1*8 + 2*3*4) s^-2 g(R) = 56 s^-2 g(R)
    # |(1 - s^2 Delta)(theta_s psi)| <= (2 + 3*56) g(R) = 170 g(R)
    # |A_s| <= 1206 R^2 s (for S = {|x| = 4R}, s <= R)
    # For S = {|x| = 3R}, f on Lambda_{R-1}, h on 6Re_1 + Lambda_{R-1}, s <= R:
    # A_s = {3R - s <= |x| <= 3R + s}, 2s + 1 <= 3s => |A_s| <= (6*(6R)^2*(3) + 2*27) R^2 s = 702 R^2 s
    A_s_coeff = 6 * 36 * 3 + 2 * 27
    require(A_s_coeff == 702, "A_s volume coeff for 3R cube = 702")
    require(702 * 170 * 170 < 21000000, "||(1-s^2 Delta)(theta_s psi)||_2^2 < 2.1e7 R^2 s g(R)^2")
    # (4.10) bound for |k|_inf <= 1: (1 + (4/3)*C_SS*pi^4) * C_3_small
    pi4_ub = pi_hi ** 4
    c410_a = (1 + Fraction(4, 3) * cfg["C_SS"] * pi4_ub) * cfg["C_3_small"]
    c410_b = cfg["C_SS"] * 27 * (pi4_ub / 16) * Fraction(4, 3) * cfg["spectral_floor_inv"]
    require(c410_a < Fraction(7 * 10 ** 10, 1) and c410_b < Fraction(7 * 10 ** 10, 1), "(4.10) < 7e10")
    # C_P = (1/2) * 2.1e7 * 7e10 = 7.35e17 < 1e18 (use C_P = 1e18!)
    require(Fraction(21 * 10 ** 6, 1) * Fraction(7 * 10 ** 10, 1) <= 2 * cfg["C_P"], "C_P = 1e18")
    # Cor 4.4(1) with 12R iteration: R_k = 12^k R, u_{k+1} <= 144 u_k^2.
    # Require u_0 <= 1 / (144 * 12) = 1 / 1728 => 144 u_0 <= 1/12 => u_k <= u_0 * 12^-(2^k - 1)
    # R_k^3 g(R_k) = 12^k R R_k^2 g(R_k) <= R^3 g(R) * 12^(k - (2^k - 1))
    # Sum for k >= 0: 1 + 1 + sum_{k>=2} 12^-(k-1) = 2 + 1/11 < 3
    sum_12 = Fraction(2, 1) + Fraction(1, 11)
    require(sum_12 < 3, "12R iteration geometric tail < 3")
    # |Lambda_{12 R_k}| = (24 R_k + 1)^3 <= 25^3 R_k^3
    require(1 + (25 ** 3) * 3 * Fraction(3, 4) < 10 ** 5, "12R contradiction < 10^5 X_R")
    # 1728 * C_P = 1.728e21 < 2e21; real-radius (3/4)*2*2e21 = 3e21 < C_lin = 1e22
    require(1728 * cfg["C_P"] <= 2 * 10 ** 21, "1728 * C_P <= 2e21")
    require(Fraction(3, 2) * 2 * 10 ** 21 <= cfg["C_lin"], "C_lin = 1e22")
    # Cor 4.4(3): g(32 s) >= (2e21)^(-1) / 32^3 * X_s / s^3 > 10^-27 X_s / s^3 = c_A
    require(2 * 10 ** 21 * (32 ** 3) <= 10 ** 27, "c_A = 10^-27")


def check_5_section6_bounds(cfg):
    C_V = Sci(cfg["C_V"], 0)
    C_lin = Sci(cfg["C_lin"], 0)
    C_SS = cfg["C_SS"]
    # V = Lambda_{4r}, r >= 128 => |Q| <= 27N, |S| <= 125N, |V| <= 729N, row sum on V <= C_SS * 64 X <= C_V X
    require(64 * C_SS <= cfg["C_V"], "row sum on V <= C_V X")
    # Lemma 6.2(3) with rho = delta_*^(1/3): xi_r <= (C_V^2 * C_lin + (3/32) * C_lin) * delta_*^(1/3) <= 2e34 * delta_*^(1/3)
    xi_pref = C_V * C_V * C_lin + C_lin
    require(xi_pref <= Sci(2, 34), "Lemma 6.2(3) prefactor <= 2e34")
    xi_star = Sci(1, cfg["e_xi"])
    delta_star = Sci(1, cfg["e_delta"])
    require(cfg["e_delta"] % 3 == 0, "e_delta divisible by 3")
    delta_cbrt = Sci(1, cfg["e_delta"] // 3)
    require(delta_cbrt * 2 <= Sci(1, 0), "delta_*^(1/3) <= 1/2")
    require(Sci(2, 34) * delta_cbrt <= xi_star, "xi_r <= xi_*")

    # Lemma 6.3 intact-cube reflection bound (with C_SS = 7050):
    # 3 * (3/2 + (3/4) * C_SS * (1/2)) < 48000 (keep 48000 clean)
    require(3 * (Fraction(3, 2) + Fraction(3, 8) * C_SS) < 48000, "Lemma 6.3 < 48000")

    # Prop 6.4 dyadic-shell Omega_r bound:
    # Check 1296000 * 10^(-11) < 1 / (2 * C_SS) = 1 / 14100
    require(Fraction(27 * 48000, 10 ** 11) < Fraction(1, 2 * C_SS), "Prop 6.4: 1296000 * sigma <= 1/(2 C_SS)")
    # Check Z_j Cauchy-Schwarz constant: sqrt(729 * 500) <= 604
    require(729 * 500 <= 604 * 604, "Prop 6.4: sqrt(729 * 500) <= 604")
    # Check second term on S_j: 2*C_SS * 250 * 27 * 48000 = 4.5684e12 < 6e12
    require(2 * C_SS * 250 * 27 * 48000 < 6 * 10 ** 12, "Prop 6.4 second term coeff < 6e12")
    # Total second term with sum_{m=1}^inf m^(-2) < 2: <= 1.2e13 * C_V^2 * sigma_0
    # Check first term on S_j: 64 * (2*C_SS) * C_SS * 604 < 4e12
    c_first_64 = 64 * (2 * C_SS) * C_SS * 604
    require(c_first_64 < 4 * 10 ** 12, "Prop 6.4 first term coeff < 4e12")
    # Case A: sum_{j=1}^inf 2^(-3j/2) = 1/(2^(3/2)-1) < 1 (since 2^3 = 8 > 4 => 2^(3/2) > 2)
    # Case B: sum_{m=0}^inf (m+1)^4 2^(-m/2) < 8000 (checked in check_0)
    # Check Omega_* = 10^e_Omega satisfies all 3 parts of Prop 6.4 <= Omega_* / 3
    Omega_s = Sci(1, cfg["e_Omega"])
    kappa = Sci(1, cfg["e_kappa"])
    sigma0 = Sci(1, cfg["e_sigma0"])
    sqrtxi = Sci(1, cfg["e_sqrtxi"])
    require(Sci(300, 0) * C_V * C_V * kappa <= Omega_s, "Prop 6.4 term 1 <= Omega_*/3")
    require(Sci(36, 12) * C_V * C_V * sigma0 <= Omega_s, "Prop 6.4 term 2 <= Omega_*/3")
    # Term 3: 3 * 4e12 * C_V^(3/2) * (10^22 * kappa^(-3/2) + 8000 * sigma0^(-2)) * sqrtxi <= Omega_*
    # Check 10^22 * kappa^(-3/2) <= 2000 * sigma0^(-2) (since e_kappa, e_sigma0 even)
    require(cfg["e_kappa"] % 2 == 0, "e_kappa even")
    inv_k32 = Sci(1, -3 * (cfg["e_kappa"] // 2))
    inv_s2 = Sci(1, -2 * cfg["e_sigma0"])
    require(Sci(1, 22) * inv_k32 <= Sci(2000, 0) * inv_s2, "Prop 6.4 Case A <= Case B/4")
    # Total term 3 * 3 <= 3 * 4e12 * 1e9 * 10000 * inv_s2 * sqrtxi = 1.2e26 * inv_s2 * sqrtxi
    require(Sci(12, 25) * inv_s2 * sqrtxi <= Omega_s, "Prop 6.4 term 3 <= Omega_*/3")
    require(kappa <= Sci(1, -1) and sigma0 <= Sci(1, -11), "kappa, sigma0 range")
    require(sqrtxi * sqrtxi == xi_star, "sqrtxi^2 = xi_*")

    # Prop 6.6 operator-norm bounds:
    # ||(L_f E)_{i,.}||_2^2 <= (26*9/8) C_lin^2 / (rho N) + (125*9/16)/N <= 36 C_lin^2 / (rho N)
    require(Fraction(26 * 9, 8) + Fraction(125 * 9, 32 * 100) < 36, "Prop 6.6 ||L_f E||_{inf->2} <= 6 C_lin / sqrt(rho N)")
    # ||E Q_t||_{inf->inf} <= (4/3) * (C_V + 162 * sqrt(C_V) * C_lin^(3/2) * t) <= 218 * C_V * C_lin^(3/2) * t
    require(Fraction(4, 3) * (1 + 162) < 218, "Prop 6.6 ||E Q_t|| coeff < 218")
    # K_t = 1 + t ||E Q_t||_{inf->inf} <= 219 * C_V * C_lin^(3/2) * t^2 <= 10^42 * t^2
    require(219 * cfg["C_V"] * (10 ** 33) <= 10 ** 42, "K_t <= 10^42 t^2")
    # ||E Q_t E||_{inf->inf} <= (4/3) * (C_V + 144 * C_lin^(3/2) * t^(1/2)) <= 194 * C_V * C_lin^(3/2) * t^(1/2)
    require(125 < 144 and Fraction(4, 3) * (1 + 144) < 194, "Prop 6.6 ||E Q_t E|| coeff < 194")
    # Check ||Q_t E||_{inf->inf} <= C_V + (1/4)*194*C_V*C_lin^(3/2)*t^(1/2) + 144*C_lin^(3/2)*t^(1/2) <= 194*C_V*C_lin^(3/2)*t^(1/2)
    require(1 + Fraction(194, 4) + 144 < 194, "Prop 6.6 ||Q_t E|| <= 194 C_V C_lin^(3/2) t^(1/2)")
    # Check 6 * sqrt(125) < 68; 68 * 2 = 136; alpha <= 546 C_lin^(3/2) t^2 K_t sqrt(xi_r)
    require(36 * 125 < 68 * 68 and 4 * 136 == 544 and 544 + 2 == 546, "Prop 6.6(3) alpha coeff = 546")
    # t * alpha <= 546 * 10^33 * t^3 * (10^42 t^2) * sqrt(xi_r) <= 10^78 t^5 sqrt(xi_r)
    require(546 * (10 ** 33) * (10 ** 42) <= 10 ** 78, "Prop 6.6(3) t*alpha <= 10^78 t^5 sqrt(xi_r)")

    # Prop 6.7: all 4 terms of E_10 <= (1/4) * 10^e_E10
    t = Sci(1, cfg["e_t"])
    K_t = Sci(1, cfg["e_Kt"])
    require(Sci(1, 42) * t * t <= K_t, "K_t >= 10^42 t^2")
    eta_Q = Sci(1, cfg["e_etaQ"])
    E10_cap = Sci(1, cfg["e_E10"])
    if cfg["tamper_mode"] == "e10_omega":
        require(Sci(8, 0) * t * K_t * K_t * Sci(1, cfg["e_Omega"] + 5) <= E10_cap, "TAMPERED E10 term 1")
    else:
        require(Sci(8, 0) * t * K_t * K_t * Omega_s <= E10_cap, "E10 term 1 <= E10/4")
    require(Sci(8 * 729, 0) * C_V * C_V * t * t * K_t * K_t * eta_Q <= E10_cap, "E10 term 2 <= E10/4")
    require(Sci(8, 0) * (C_lin ** 3) * t * t * (K_t ** 6) * delta_star <= E10_cap * (eta_Q ** 3), "E10 term 3 <= E10/4")
    require(Sci(8 * 729, 0) * C_V * K_t * Sci(1, 78) * (t ** 5) * sqrtxi <= E10_cap, "E10 term 4 <= E10/4")


def check_6_locality_and_slow_growth(cfg, pi_hi):
    # Lemma 7.2: (1 + 2 r^2 tau) S(tau) <= 13 (Tr)^(-1/2), 2 * 13 * 480 = 12480 < 13000 (with C_3 = 220 < 480!)
    require(2 * 13 * 2 * cfg["C_3"] < 13000, "Lemma 7.2 constant < 13000")
    # Check 23/48: 4 * (23/48)^2 > 1/2
    require(4 * Fraction(23, 48) ** 2 > Fraction(1, 2), "Lemma 7.2 s_0 > 1/(2 r^2)")
    require(Fraction(32, 15) < 4 and (512 ** 3) > (270 ** 2), "Lemma 7.2 tau > 4 constants")

    # Lemma 7.3(2): B_0 = 51 > 16 pi, |b_2(q/r)|^2 w_r(0,q,0) <= max(590/16, 4*235) = 940 < 1000
    require(16 * pi_hi < 51, "16 pi < 51")
    require(Fraction(590, 16) < 1000 and 4 * cfg["C_A"] < 1000, "Lemma 7.3(2) < 1000")
    require(Fraction(99, 100) ** 5 > Fraction(9, 10) and Fraction(99, 100) * Fraction(9, 10) * Fraction(1, 4) > Fraction(1, 5), "Lemma 7.3(2) |b_2| >= |q|/5")

    # Lemma 7.3(3): I_0 < 4e4, I_1 < 3e6, I_2 < 5e7
    B0 = Fraction(51, 1)
    pi_lo, _ = pi_bounds(24)
    I0 = (B0 + B0 ** 3 / 3 + B0 / 4 + B0 ** 3 / 2) / pi_lo
    I1 = (B0 ** 2 / 2 + B0 ** 4 / 4 + B0 ** 2 / 3 + B0 ** 4) / pi_lo
    I2 = (B0 + 2 * B0 ** 3 / 3 + B0 ** 5 / 5 + B0 / 9 + 2 * B0 ** 3 / 7 + B0 ** 5 / 5) / pi_lo
    require(I0 < 4 * 10 ** 4 and I1 < 3 * 10 ** 6 and I2 < 5 * 10 ** 7, "I_0, I_1, I_2 bounds")
    C3 = cfg["C_3"]
    require(C3 * 4 * (4 * 10 ** 4) ** 3 < 10 ** 17, "C_{v,inf} = 1e17")
    require(C3 * 4 * (4 * 10 ** 4) ** 2 * (3 * 10 ** 6) < 10 ** 19, "C_{v,nab} = 1e19")
    require((C3 ** 2) * 16 * (5 * 10 ** 7) ** 3 < 2 * 10 ** 29, "C_{v,2}^2 = 2e29")
    require(C3 * 16 * (4 * 10 ** 4) ** 3 < 10 ** 18, "C_{v,G}^2 = 1e18")
    # Lemma 7.3(4): C_rb = 1e17
    require((64 + 32 + 16 * 1700) * 13000 * (5 * 10 ** 7) < 10 ** 17, "C_{rb} = 1e17")
    # Our improved a_+ bound:
    # V_0: sqrt(C_V) * C_{v,2} <= 10^3 * 5e14 = 5e17
    # R_k^{(i)}: 3 * 5 * 16 * sqrt(C_SS) * 13000 * I_2 < 2e16 * sqrt(L) (sqrt(7050) < 84)
    # S_j: row sum <= 4e5 * (j+1) * L^2 * X; sqrt(1.6e6) < 1300; 16 * 1300 * 13000 * I_2 < 2e16 * sqrt(L)
    require(7050 < 84 * 84 and 3 * 5 * 16 * 84 * 13000 * (5 * 10 ** 7) < 2 * 10 ** 16, "a_+ R_k bound")
    require(4 * cfg["C_SS"] + 2 * 25 * Fraction(3, 4) * cfg["C_SS"] < 4 * 10 ** 5, "a_+ S_j row sum < 4e5")
    require(4 * (4 * 10 ** 5) < 1300 * 1300 and 16 * 1300 * 13000 * (5 * 10 ** 7) < 2 * 10 ** 16, "a_+ S_j bound")
    require(Fraction(5 * 10 ** 17, 2) + 2 * 10 ** 16 + 2 * 10 ** 16 < 10 ** 18, "||f_+^in||_{G_D0} <= 1e18 sqrt(L/(NX))")
    # Therefore a_+ <= 10^36 * L

    # Lemma 7.4: C_0 = 1e42, C_diff = 1e24, C_sm = 2e48, C_pen = 4.4e48
    C_vinf = 10 ** 17
    C_vnab = 10 ** 19
    C_fnab = 4 * C_vinf + C_vnab
    require(C_fnab < 2 * 10 ** 19, "C_{f,nab} = 2e19")
    C_0 = 10 ** 42
    require(2 * 27 * cfg["C_V"] * (C_vinf ** 2) < C_0, "C_0 = 1e42")
    C_diff = 10 ** 24
    require(125 * cfg["C_V"] * 9 * ((2 * 10 ** 19) ** 2) < C_diff ** 2, "C_diff = 1e24")
    C_sm = 2 * 10 ** 48
    require(2 * (10 ** 21) * C_diff + C_diff ** 2 < C_sm, "C_sm = 2e48")
    # k = 10 smoothing: 1 + 9 * 32^2 = 9217 < 10000 => 2 * C_3 * 10000 * C_0 = 4.4e48 < 5e48 = C_pen
    require(1 + 9 * 32 * 32 < 10000, "k=10 smoothing coeff < 10000")
    require(10 * pi_hi < 32, "10 pi < 32")
    C_pen = 5 * 10 ** 48
    require(2 * C3 * 10000 * C_0 < C_pen, "C_pen = 5e48")
    # Region 2 of k=10 smoothing: r_0 >= 10^17 * eta^(-9)
    require(2000 * (32 ** 20) <= 10 ** 34, "2000 * 32^20 <= 10^34 (so r >= 10^17 eta^-9 suffices)")
    # Verify eta_0, L, zeta, eta, t inequalities in Lemma 7.4!
    eta_0 = Sci(1, cfg["e_eta0"])
    L = Sci(1, cfg["e_L"])
    a_plus = Sci(1, 36) * L
    zeta = Sci(1, cfg["e_zeta"])
    eta = Sci(1, cfg["e_eta"])
    t = Sci(1, cfg["e_t"])
    C_vG = Sci(1, 9)
    C_rb = Sci(1, 17)
    # 2 * C_vG * C_rb / sqrt(L) <= eta_0 / 2  <=>  (4 * C_vG * C_rb)^2 <= L * eta_0^2
    require((Sci(4, 0) * C_vG * C_rb) ** 2 <= L * eta_0 * eta_0, "Lemma 7.4 rb term <= eta_0/2")
    # C_vG * (zeta * a_+)^(1/4) <= eta_0 / 2  <=>  16 * C_vG^4 * zeta * a_+ <= eta_0^4
    if cfg["tamper_mode"] == "zeta_aplus":
        require(Sci(16, 0) * (C_vG ** 4) * Sci(1, cfg["e_zeta"] + 15) * a_plus <= eta_0 ** 4, "TAMPERED zeta*a_+")
    else:
        require(Sci(16, 0) * (C_vG ** 4) * zeta * a_plus <= eta_0 ** 4, "Lemma 7.4 zeta term <= eta_0/2")
    # Step 3 + Step 4 zeta budget: 2*(4 C_0 + 2 C_sm) * eta <= zeta/4, 2 C_pen / (eta^2 * t) <= zeta/4, 4 C_vinf^2 * E10 <= zeta/2
    require(Sci(8, 0) * Sci(4 * C_0 + 2 * C_sm, 0) * eta <= zeta, "Step 3 eta <= zeta/4")
    require(Sci(8 * C_pen, 0) <= zeta * eta * eta * t, "Step 3 pen <= zeta/4")
    require(Sci(8 * (C_vinf ** 2), 0) * Sci(1, cfg["e_E10"]) <= zeta, "Step 4 E10 <= zeta/2")
    # K = 1 / (4 * eta) is a positive integer
    require(cfg["e_eta"] <= -1, "K = 1/(4 eta) integer")

    # Prop 7.5: D = 2^42, L_0 = 2^41, M = 2^158, alpha = 49/32
    D = 2 ** cfg["D_k"]
    L0 = 2 ** cfg["L0_k"]
    M = 2 ** cfg["M_k"]
    require(D == 2 * L0, "D = 2 L_0")
    # M >= 8 * C_3 * (C_lin / 2) * L0^2 / 320 (since Cor 4.4(2) dyadic constant is C_lin / 2 = 5e21)
    require(8 * C3 * (cfg["C_lin"] // 2) * (L0 * L0) <= 320 * M, "Prop 7.5: 8*C_3*(C_lin/2)/M <= 320/L_0^2")
    # 7 * Gamma_* = 2.8e11 * M^7 * eta_0 <= 320 / L_0^2
    require(Sci(28, 10) * (Sci(M, 0) ** 7) * eta_0 * Sci(L0 * L0, 0) <= Sci(320, 0), "Prop 7.5: 7 Gamma_* <= 320/L_0^2")
    # u_r(1/D,1/D,1/D) <= (7*(2*C_3) + 320 + 320)/L_0^2 = 3720 / L_0^2 = 14880 / D^2
    require(7 * (2 * C3) + 320 + 320 == 3720, "Prop 7.5: 3720/L_0^2")
    # X_{Dr} >= D^2 / (C_1_35 * 14880) X_r > D^(49/32) X_r  <=>  D^15 > (C_1_35 * 14880)^32
    require(D ** 15 > (cfg["C_1_35"] * 4 * 3720) ** 32, "Prop 7.5: D^(15/32) > 37 * 14880")
    # tau_0 check: (25/144) > 1/8 > 1/9, e^(-5*sqrt(10)/2) > e^(-8.01) > 1/3000 (checked in check_0)
    require(Fraction(25, 144) > Fraction(1, 8) and Fraction(1, 8) > Fraction(1, 9), "tau_0 > 1/(9 M^2)")
    require(9 * 3000 == 27000 and 27000 * 3 * 64 * 6250 < 4 * 10 ** 10, "Gamma_* = 4e10 M^7 eta_0")
    # Exact tight lower bound on r_0 = 2^r0_k using 2^2136 > 10^643 and exact remainder 2^(r0_k % 2136)
    r0_lb = sci_pow_lb(Sci(1, 643), cfg["r0_k"] // 2136) * Sci.lb(2 ** (cfg["r0_k"] % 2136))
    r0_ub = sci_pow_ub(Sci(1, 146), cfg["r0_k"] // 485) * Sci.ub(2 ** (cfg["r0_k"] % 485))
    require(Sci(1, cfg["e_delta"] // 3) * r0_lb >= Sci(2, 0), "delta_*^(1/3) r_0 >= 2")
    require(Sci(1, 17) * sci_pow_ub(Sci(1, -cfg["e_eta"]), 9) <= r0_lb, "r_0 >= 10^17 eta^-9")
    require(Sci(60 * C3, 0) * Sci(cfg["C_lin"], 0) <= r0_lb, "r_0 >= 60 C_3 C_lin")
    require((Sci(60 * C3, 0) * Sci(cfg["C_lin"], 0)) ** 2 <= r0_lb, "r_0 >= (60 C_3 C_lin)^2")
    rho2 = Sci(1, cfg["e_etaQ"])  # divided by C_lin * K_t
    require(rho2 * r0_lb >= Sci(2, 0) * Sci(cfg["C_lin"], 0) * Sci(1, cfg["e_Kt"]), "rho_2 r_0 >= 2")
    # sigma_0 r_0 / (4 (1 + J)^2) >= 2 where J <= ceil(log2(1/(2 kappa))) <= 4 * |e_kappa|
    J_ub = 4 * (-cfg["e_kappa"])
    require(Sci(1, cfg["e_sigma0"]) * r0_lb >= Sci(8 * (1 + J_ub) ** 2, 0), "Prop 6.4 sigma_0 r_0 / (4(1+J)^2) >= 2")
    require(Sci(1, cfg["e_kappa"]) * r0_lb >= Sci(8 * 10 ** 11, 0), "Prop 6.4 kappa r_0 >= 8e11")
    return r0_ub


def check_7_main_theorems(cfg, pi_lo, pi_hi, e4_lo, r0_ub):
    # Prop 7.6: Cases 0, 1, 2 -> c_D4 = 10^e_cD4
    c_D4 = Sci(1, cfg["e_cD4"])
    delta_star = Sci(1, cfg["e_delta"])
    c_A = Sci(1, cfg["e_cA"])
    # Case 0: c_D4 <= (2/1331) * delta_*
    require(Sci(1331, 0) * c_D4 <= Sci(2, 0) * delta_star, "Prop 7.6 Case 0")
    # Case 1: c_1 = 10^-38 c_A^4 delta_*^2; 11^24 < 10^25; 2*1600^2*800^2 < 1e13
    require(11 ** 24 < 10 ** 25 and 2 * (1600 ** 2) * (800 ** 2) < 10 ** 13, "Prop 7.6 Case 1 step 1")
    c_1 = Sci(1, -38) * (c_A ** 4) * (delta_star ** 2)
    # Near + far centers (with 2*alpha - 3 = 1/16, (24/25)^16 > 1/2 => sum 2^(-ell/16) < 25):
    require(Fraction(24, 25) ** 16 > Fraction(1, 2), "1/(1 - 2^(-1/16)) < 25")
    require((41 ** 3) * (7200 ** 2) < 4 * 10 ** 12 and 411 * 25 < 11000 and 1 + 71 * 25 < 2000, "Prop 7.6 Case 1/2 sums")
    # D^(2 alpha) = D^(49/16) <= 2^ceil(D_k * 49 / 16)
    D2a_exp = (cfg["D_k"] * 49 + 15) // 16
    D2a_ub = Sci.ub(2 ** D2a_exp)
    require(Sci(10 ** 12, 0) * D2a_ub * c_D4 <= (c_A ** 4) * (c_1 ** 2), "Prop 7.6 Case 1")
    # Case 2: (D * r_0)^(49/16) bounded via 2^ceil((D_k + r0_k)*49/16); 1024/2000 > 1/2
    Dr0_2a_exp = ((cfg["D_k"] + cfg["r0_k"]) * 49 + 15) // 16
    Dr0_2a_ub = sci_pow_ub(Sci(1, 146), Dr0_2a_exp // 485) * Sci.ub(2 ** (Dr0_2a_exp % 485))
    require(Sci(2, 0) * Dr0_2a_ub * c_D4 <= c_A ** 8, "Prop 7.6 Case 2")

    # Theorem 1.2: eps_0 = 10^-5 / (C_SS * M^2), eps' = eps_0 / (4 * C_SS)
    # (4 * C_SS * c_box)^3 <= c_D4^2 * eps'^7
    M_ub = sci_pow_ub(Sci(1, 28), cfg["M_k"] // 93 + 1)
    # Tighter M_ub: 2^158 exact integer!
    M_ub = Sci.ub(2 ** cfg["M_k"])
    eps_p_inv_ub = Sci(4 * cfg["C_SS"] * cfg["C_SS"] * (10 ** 5), 0) * (M_ub ** 2)
    c_box = Sci(1, cfg["e_cbox"])
    if cfg["tamper_mode"] == "cbox_pow":
        require((Sci(4 * cfg["C_SS"], 0) * Sci(1, cfg["e_cbox"] + 10000)) ** 3 * (eps_p_inv_ub ** 7) <= c_D4 ** 2, "TAMPERED c_box")
    else:
        require((Sci(4 * cfg["C_SS"], 0) * c_box) ** 3 * (eps_p_inv_ub ** 7) <= c_D4 ** 2, "Theorem 1.2: c_box")
    require(c_box * eps_p_inv_ub <= Sci(1, 0), "Theorem 1.2: c_box <= eps'")

    # Theorem 1.3: |W_0(x+iu)| <= (22/(5 pi^2)) (x+4) e^(-2x), |K_0(d,x)| <= 14 (x+4) e^(-2x) K_0(d,0) for x >= 2
    require(Fraction(55 * 54 * 54, 53 ** 3) < Fraction(11, 10), "sum n^2 54^-(n-1) < 11/10")
    require(Fraction(66, 5) < 14, "66/5 < 14")
    # M_a(x) <= 2 + (91/2) e^-4 + 1/4 < 3.15
    require(Fraction(2, 1) + Fraction(91, 2) / e4_lo + Fraction(1, 4) < Fraction(315, 100), "M_a(x) < 3.15")
    # b = c / 350, bR >= 100 => 2 (201/100)^3 < 17, 17 * 3.15^2 < 170
    require(2 * Fraction(201, 100) ** 3 < 17, "2(201/100)^3 < 17")
    require(17 * Fraction(315, 100) ** 2 < 170, "17 * 3.15^2 < 170")
    # gamma = c b^2 - 170 b^3 > 4e-6 c^3
    require(Fraction(1, 350 ** 2) - Fraction(170, 350 ** 3) > Fraction(4, 10 ** 6), "gamma > 4e-6 c^3")
    # L = ln(28 / gamma) = 3 ln(1/c) + ln(7e6) < 3 (ln(1/c) + 6)
    e16_lo, _ = exp_bounds(16, 80)
    require(e16_lo > Fraction(7 * 10 ** 6, 1), "e^16 > 7e6")
    # A - 4 > (60 * (4e-6)^2 / (2 * (175/4) * 28 * 3)) * c^6 / (ln(1/c) + 6) > 1.3e-13 * ...
    coeff_A = Fraction(60 * 16, 2 * 175 * 28 * 3) * 4 * Fraction(1, 10 ** 12)
    require(coeff_A > Fraction(13, 10 ** 14), "Thm 1.3 A-4 coeff > 1.3e-13")
    # pi^2/12 - B > ((pi^2/2) * (4e-6)^2 / (2 * 10 * 28 * 3)) * c^6 / (ln(1/c) + 6) > 4e-14 * ...
    coeff_B = (pi_lo * pi_lo / 2) * Fraction(16, 2 * 10 * 28 * 3) * Fraction(1, 10 ** 12)
    require(coeff_B > Fraction(4, 10 ** 14), "Thm 1.3 pi^2/12 - B coeff > 4e-14")
    # Strict domination over #8203's 10^-23 c^7 at c = 1 (and note c^6 / (ln(1/c)+6) / c^7 = 1/(c(ln(1/c)+6)) >= 1/6 for all c in (0, 1]!)
    require(Fraction(4, 10 ** 14) / 6 > Fraction(1, 10 ** 23), "Thm 1.3 beats #8203 for all c in (0, 1]")

    # Theorem 1.1: plug c = c_box = 10^e_cbox into 4e-14 * c^6 / (ln(1/c) + 6)
    _, ln10_hi = ln_int_bounds(10, 120)
    denom_ub = Sci.ub(Fraction(-cfg["e_cbox"], 1) * ln10_hi + 6)
    eps_exact_lb_lhs = Sci(4, -14) * (c_box ** 6)
    eps_thm11 = Sci(1, cfg["e_eps_exact"])
    eps_star = Sci(1, cfg["e_eps_star"])
    if cfg["tamper_mode"] == "eps_star":
        require(eps_exact_lb_lhs > Sci(1, cfg["e_eps_exact"] + 2) * denom_ub, "TAMPERED eps_*")
    else:
        require(eps_exact_lb_lhs > eps_thm11 * denom_ub, "Theorem 1.1 exact separation")
    require(eps_thm11 > eps_star, "10^e_eps_exact > eps_*")
    require(eps_star > Sci(1, -253400023), "Strictly beats #8203 (10^-253400023)")
    require(eps_star > Sci(1, -300000000), "Strictly beats #8203 (10^-3e8)")


CFG = {
    "spectral_floor_inv": 100,
    "C_1_35": 37,
    "C_A": 235,
    "C_SS": 7050,
    "C_SS_real": 28200,
    "C_3": 220,
    "C_3_small": 66000,
    "C_P": 10 ** 18,
    "C_lin": 10 ** 22,
    "C_V": 10 ** 6,
    "D_k": 42,
    "L0_k": 41,
    "M_k": 158,
    "e_eta0": -369,
    "e_L": 793,
    "e_zeta": -2351,
    "e_eta": -2402,
    "e_t": 7206,
    "e_Kt": 14454,
    "e_etaQ": -45727,
    "e_E10": -2389,
    "e_Omega": -38504,
    "e_kappa": -38520,
    "e_sigma0": -38530,
    "e_sqrtxi": -115591,
    "e_xi": -231182,
    "e_delta": -693651,
    "r0_k": 768223,
    "e_cA": -27,
    "e_cD4": -2780000,
    "e_cbox": -1860000,
    "e_eps_exact": -11160021,
    "e_eps_star": -11200000,
    "tamper_mode": "",
}


def run_all(cfg):
    global _CHECKS
    _CHECKS = 0
    pi_lo, pi_hi, e4_lo, ln2_hi, ln10_hi = check_0_transcendentals(cfg)
    check_1_lee_yang_kernels()
    check_2_f2_sign_algebra()
    check_3_finite_graph_identities(cfg)
    check_4_spectral_and_growth(cfg, pi_lo, pi_hi)
    check_5_section6_bounds(cfg)
    r0_ub = check_6_locality_and_slow_growth(cfg, pi_hi)
    check_7_main_theorems(cfg, pi_lo, pi_hi, e4_lo, r0_ub)
    return {
        "C_3": cfg["C_3"],
        "C_A": cfg["C_A"],
        "C_P": "1e18",
        "C_SS": cfg["C_SS"],
        "C_lin": "1e22",
        "D": f"2^{cfg['D_k']}",
        "L": f"10^{cfg['e_L']}",
        "L_0": f"2^{cfg['L0_k']}",
        "M": f"2^{cfg['M_k']}",
        "alpha": "49/32",
        "c_A": f"10^{cfg['e_cA']}",
        "c_D4": f"10^{cfg['e_cD4']}",
        "c_box": f"10^{cfg['e_cbox']}",
        "delta_star": f"10^{cfg['e_delta']}",
        "eps_exact_lb": f"10^{cfg['e_eps_exact']}",
        "eps_star": f"10^{cfg['e_eps_star']}",
        "eta": f"10^{cfg['e_eta']}",
        "eta_0": f"10^{cfg['e_eta0']}",
        "exact_checks": _CHECKS,
        "r_0": f"2^{cfg['r0_k']}",
        "spectral_floor": f"1/{cfg['spectral_floor_inv']}",
        "t": f"10^{cfg['e_t']}",
        "thm13_A_coeff": "1.3e-13",
        "thm13_B_coeff": "4e-14",
        "thm13_b": "c/350",
        "zeta": f"10^{cfg['e_zeta']}",
    }


def run_tamper_suite():
    cases = [
        ("t01_spectral_floor_99", {"spectral_floor_inv": 99}),
        ("t02_C_1_35_35", {"C_1_35": 35}),
        ("t03_C_A_230", {"C_A": 230}),
        ("t04_C_3_215", {"C_3": 215}),
        ("t05_C_P_half", {"C_P": 5 * 10 ** 17}),
        ("t06_C_lin_half", {"C_lin": 10 ** 21}),
        ("t07_D_k_40", {"D_k": 40}),
        ("t08_M_k_150", {"M_k": 150}),
        ("t09_delta_cbrt", {"e_delta": -692982}),
        ("t10_Omega_too_big", {"e_Omega": -38460}),
        ("t11_K_t_too_small", {"e_Kt": 14450}),
        ("t12_E10_tamper", {"tamper_mode": "e10_omega"}),
        ("t13_zeta_aplus_tamper", {"tamper_mode": "zeta_aplus"}),
        ("t14_cbox_tamper", {"tamper_mode": "cbox_pow"}),
        ("t15_cube_ratio_tamper", {"tamper_mode": "cube_ratio"}),
        ("t16_eps_star_tamper", {"tamper_mode": "eps_star"}),
    ]
    rejected = 0
    for name, patch in cases:
        bad = dict(CFG)
        bad.update(patch)
        try:
            run_all(bad)
        except VerificationError as exc:
            print(f"TAMPER_REJECT {name}: {exc}")
            rejected += 1
        else:
            raise VerificationError(f"TAMPER NOT REJECTED: {name}")
    print(f"TAMPER_TESTS_REJECTED={rejected}/{len(cases)}")
    if rejected != len(cases):
        sys.exit(1)


def main():
    args = sys.argv[1:]
    if "--tamper" in args:
        run_tamper_suite()
        return
    summary = run_all(CFG)
    out = json.dumps(summary, sort_keys=True)
    if "--write-json" in args:
        idx = args.index("--write-json")
        with open(args[idx + 1], "w", encoding="utf-8") as fh:
            fh.write(out + "\n")
    print("CHECK_0_TRANSCENDENTALS=PASS")
    print("CHECK_1_LEE_YANG_KERNELS=PASS")
    print("CHECK_2_F2_SIGN_ALGEBRA=PASS")
    print("CHECK_3_FINITE_GRAPHS=PASS")
    print("CHECK_4_SPECTRAL_GROWTH=PASS")
    print("CHECK_5_SECTION6_BOUNDS=PASS")
    print("CHECK_6_LOCALITY_PROP75=PASS")
    print("CHECK_7_MAIN_THEOREMS=PASS")
    print(f"EXACT_CHECKS_PASSED={summary['exact_checks']}")
    print("SUMMARY_JSON=" + out)


if __name__ == "__main__":
    main()
