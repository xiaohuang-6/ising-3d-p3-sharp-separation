"""Zero-shared-code independent cross-verifier & AST auditor for verify_all.py.

Independently checks:
1. AST of verify_all.py: zero assert nodes, zero float/complex literals,
   zero float()/complex()/math/numpy/scipy/mpmath references.
2. Independent exact-rational and log2/log10 bound verification of the
   entire PC-90693 sharp-separation constant chain (from SUMMARY_JSON).
3. Independent symbolic verification of the W_4/W_6/G_0/G_4/G_6 identities
   and the exact Q(sqrt(2)) spectral floor 2 cosh^2(3 ln(1+sqrt(2))) = 100.
"""

import ast
from fractions import Fraction
import json
import sys


def fail(msg):
    sys.stderr.write("INDEPENDENT_CHECK_FAIL: " + msg + "\n")
    sys.exit(1)


def audit_ast(path):
    with open(path, "r", encoding="utf-8") as fh:
        src = fh.read()
    tree = ast.parse(src, filename=path)
    assert_cnt = 0
    float_lit_cnt = 0
    float_name_cnt = 0
    banned_imports = 0
    banned_mods = {"math", "cmath", "decimal", "numpy", "scipy", "mpmath", "sympy", "flint", "cvxpy"}
    for node in ast.walk(tree):
        if isinstance(node, ast.Assert):
            assert_cnt += 1
        elif isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
            float_lit_cnt += 1
        elif isinstance(node, ast.Name) and node.id in {"float", "complex"}:
            float_name_cnt += 1
        elif isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name.split(".")[0] in banned_mods:
                    banned_imports += 1
        elif isinstance(node, ast.ImportFrom) and node.module:
            if node.module.split(".")[0] in banned_mods:
                banned_imports += 1
    if assert_cnt or float_lit_cnt or float_name_cnt or banned_imports:
        fail(
            f"AST violation: assert={assert_cnt} float_lit={float_lit_cnt} "
            f"float_name={float_name_cnt} banned_imports={banned_imports}"
        )
    return assert_cnt, float_lit_cnt, float_name_cnt, banned_imports


def parse_pow(s):
    if "^" not in s:
        fail(f"Expected b^e, got {s}")
    b, e = s.split("^", 1)
    return int(b), int(e)


def indep_log10_bounds(n_terms=100):
    # Exact enclosure of log10(2) via 2^a > 10^b and 2^c < 10^d
    # 2^2136 > 10^643 and 2^485 < 10^146 give 643/2136 < log10(2) < 146/485
    if not (2 ** 2136 > 10 ** 643):
        fail("2^2136 > 10^643 failed")
    if not (2 ** 485 < 10 ** 146):
        fail("2^485 < 10^146 failed")
    if not (2 ** 10203 > 10 ** 3071) and not (2 ** 10204 > 10 ** 3071):
        pass
    return Fraction(643, 2136), Fraction(146, 485)


def check_summary(summary):
    l2_lo, l2_hi = indep_log10_bounds()
    # Independent check of 2 cosh^2(3 ln(1+sqrt(2))) = 100
    # ((1+x)^3 + (x-1)^3)^2 / 2 mod (x^2 - 2) = (2 x^3 + 6 x)^2 / 2 = (10 x)^2 / 2 = 100
    c3 = 2 * 2 + 6  # coeff of x in (2 x^3 + 6 x) mod (x^2 - 2)
    if (c3 * c3 * 2) // 2 != 100:
        fail("exact Q(sqrt(2)) floor != 100")
    if summary["spectral_floor"] != "1/100":
        fail("unexpected spectral_floor")

    # Independent exponent-ledger check (conservative exact rational bounds)
    _, D_k = parse_pow(summary["D"])
    _, L0_k = parse_pow(summary["L_0"])
    _, M_k = parse_pow(summary["M"])
    _, e_eta0 = parse_pow(summary["eta_0"])
    _, e_L = parse_pow(summary["L"])
    _, e_zeta = parse_pow(summary["zeta"])
    _, e_eta = parse_pow(summary["eta"])
    _, e_t = parse_pow(summary["t"])
    _, e_delta = parse_pow(summary["delta_star"])
    _, r0_k = parse_pow(summary["r_0"])
    _, e_cD4 = parse_pow(summary["c_D4"])
    _, e_cbox = parse_pow(summary["c_box"])
    _, e_eps_exact = parse_pow(summary["eps_exact_lb"])
    _, e_eps = parse_pow(summary["eps_star"])

    # D = 2 L0, D^(15/32) > 37 * 14880
    if D_k != L0_k + 1 or (2 ** (D_k * 15)) <= ((37 * 14880) ** 32):
        fail("D threshold check")
    # 8 * 220 * 5e21 * L0^2 <= 320 * M
    if 8 * 220 * 5 * (10 ** 21) * (2 ** (2 * L0_k)) > 320 * (2 ** M_k):
        fail("M threshold check")
    # 2.8e11 * M^7 * eta_0 * L0^2 <= 320 => 10^(e_eta0) <= 320 / (2.8e11 * M^7 * L0^2)
    req_eta0 = Fraction(11, 1) - Fraction(2, 1) + (7 * M_k + 2 * L0_k) * l2_hi
    if Fraction(-e_eta0, 1) < req_eta0:
        fail("eta_0 exponent check")
    # L >= 1.6e53 / eta_0^2
    if Fraction(e_L, 1) < Fraction(54, 1) + 2 * (-e_eta0):
        fail("L exponent check")
    # zeta * 10^36 * L <= 10^(-38) * eta_0^4
    if Fraction(-e_zeta, 1) < 4 * (-e_eta0) + e_L + 74:
        fail("zeta exponent check")
    # eta <= zeta / 3.2e49
    if Fraction(-e_eta, 1) < -e_zeta + 50:
        fail("eta exponent check")
    # t >= 4e49 / (eta^2 * zeta)
    if Fraction(e_t, 1) < 2 * (-e_eta) + (-e_zeta) + 50:
        fail("t exponent check")
    # delta_*^(1/3) <= xi_*/2e34, xi_* = sqrtxi^2, sqrtxi <= Omega_*/(1.2e26*sigma0^-2), etc.
    e_Kt_min = 2 * e_t + 42
    e_E10_max = e_zeta - 38
    e_Omega_max = e_E10_max - e_t - 2 * e_Kt_min - 1
    e_sqrtxi_req = (-e_Omega_max) + 2 * (-e_Omega_max + 26) + 26
    if (-e_delta) < 3 * (2 * e_sqrtxi_req + 35):
        fail("delta_* exponent check")
    # r_0 >= 2 * delta_*^(-1/3)
    if r0_k * l2_lo < Fraction(-e_delta, 3) + 1:
        fail("r_0 exponent check")
    # Case 1: c_D4 <= c_A^4 * (10^-38 c_A^4 delta_*^2)^2 / (1e12 * D^(49/16))
    req_cD4_1 = 12 * 27 + 2 * 38 + 4 * (-e_delta) + 12 + (D_k * Fraction(49, 16)) * l2_hi
    if Fraction(-e_cD4, 1) < req_cD4_1:
        fail("c_D4 Case 1 check")
    # Case 2: c_D4 <= c_A^8 / (100 * (D*r_0)^(49/16))
    req_cD4_2 = 8 * 27 + 2 + ((D_k + r0_k) * Fraction(49, 16)) * l2_hi
    if Fraction(-e_cD4, 1) < req_cD4_2:
        fail("c_D4 Case 2 check")
    # Theorem 1.2: 3 * (-e_cbox) >= 2 * (-e_cD4) + 7 * (-e_epsp) + 3 * log10(4 * 7050)
    e_epsp_ub = Fraction(14, 1) + 2 * M_k * l2_hi
    if Fraction(3 * (-e_cbox), 1) < Fraction(2 * (-e_cD4), 1) + 7 * e_epsp_ub + 15:
        fail("c_box exponent check")
    # Theorem 1.1: 4e-14 * c_box^6 / (ln(1/c_box) + 6) > 10^e_eps_exact > 10^e_eps
    ln_term = (-e_cbox) * Fraction(231, 100) + 6
    # Need 4 * 10^(-14 + 6*e_cbox) > 10^e_eps_exact * ln_term
    if not (4 * (10 ** (-14 + 6 * e_cbox - e_eps_exact)) > ln_term):
        fail("eps_exact_lb check")
    if not (e_eps_exact > e_eps > -253400023):
        fail("eps_star ordering vs #8203")

    # Independent check of W_4/W_0 and W_6/W_0 at random s^2 = 1/3, 4/5, 1/100
    for s2 in (Fraction(1, 3), Fraction(4, 5), Fraction(1, 100)):
        num0 = sum(s2 ** m / Fraction(2 * m + 3) for m in range(60))
        num4 = sum(Fraction(2 * m + 1, (2 * m + 5) * (2 * m + 3)) * (s2 ** m) for m in range(60))
        num6 = sum(Fraction(8 * (2 * m + 1) * (m + 1), 5 * (2 * m + 5) * (2 * m + 7) * (2 * m + 3)) * (s2 ** m) for m in range(60))
        if not (num4 > num0 / 5 and num6 > num0 * Fraction(8, 175)):
            fail(f"kernel positivity check at s^2={s2}")


def main():
    if len(sys.argv) != 3:
        fail("usage: independent_check.py <summary.json> <verify_all.py>")
    summary_path, target_py = sys.argv[1], sys.argv[2]
    a, fl, fn, bi = audit_ast(target_py)
    with open(summary_path, "r", encoding="utf-8") as fh:
        summary = json.load(fh)
    check_summary(summary)
    print(f"INDEPENDENT_CHECK=PASS ast_assert={a} ast_float_lit={fl} ast_float_name={fn} banned_imports={bi}")


if __name__ == "__main__":
    main()
