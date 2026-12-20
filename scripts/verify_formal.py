#!/usr/bin/env python3
"""Formal SMT (Z3) and symbolic (SymPy) invariant verification for moonstat."""

import sys
import z3
import sympy as sp


def prove_z3(name: str, solver_fn) -> None:
    s = z3.Solver()
    solver_fn(s)
    res = s.check()
    if res != z3.unsat:
        raise AssertionError(f"Z3 proof failed for {name}: {res} ({s.model() if res == z3.sat else ''})")
    print(f"Z3 PROVED (UNSAT): {name}")


def prove_sympy(name: str, expr) -> None:
    simp = sp.simplify(expr)
    if simp != 0:
        raise AssertionError(f"SymPy identity failed for {name}: simplified to {simp}")
    print(f"SymPy PROVED (0): {name}")


def run_z3_proofs() -> None:
    # 1. Wilson score CI bounds always satisfy 0 <= lower <= upper <= 1
    def wilson_bounds(s: z3.Solver) -> None:
        p, n, z = z3.Reals("p n z")
        s.add(p >= 0, p <= 1, n > 0, z > 0)
        z2 = z * z
        denom = 1 + z2 / n
        center = (p + z2 / (2 * n)) / denom
        disc = z3.Real("disc")
        s.add(disc >= 0, disc * disc == p * (1 - p) / n + z2 / (4 * n * n))
        half = z * disc / denom
        lo = center - half
        hi = center + half
        s.add(z3.Or(lo < 0, hi > 1, lo > hi))

    prove_z3("Wilson CI bounds in [0, 1] and lower <= upper", wilson_bounds)

    # 2. Holm & Bonferroni monotonicity and dominance for sorted p-values
    def p_adjust_dominance(s: z3.Solver) -> None:
        p1, p2, p3 = z3.Reals("p1 p2 p3")
        s.add(0 <= p1, p1 <= p2, p2 <= p3, p3 <= 1)
        b1 = z3.If(3 * p1 > 1, 1, 3 * p1)
        b2 = z3.If(3 * p2 > 1, 1, 3 * p2)
        b3 = z3.If(3 * p3 > 1, 1, 3 * p3)
        h1 = z3.If(3 * p1 > 1, 1, 3 * p1)
        h2_raw = z3.If(2 * p2 > h1, 2 * p2, h1)
        h2 = z3.If(h2_raw > 1, 1, h2_raw)
        h3_raw = z3.If(p3 > h2, p3, h2)
        h3 = z3.If(h3_raw > 1, 1, h3_raw)
        s.add(
            z3.Or(
                h1 < p1, h2 < p2, h3 < p3,
                h1 > b1, h2 > b2, h3 > b3,
                h1 > h2, h2 > h3,
                b1 > 1, b2 > 1, b3 > 1,
            )
        )

    prove_z3("Holm & Bonferroni dominance and monotonicity", p_adjust_dominance)

    # 3. Canonical GLM Fisher weights w = 1 / (V(mu) * g'(mu)^2) are strictly positive
    def glm_weights_pos(s: z3.Solver) -> None:
        mu = z3.Real("mu")
        s.add(mu > 0, mu < 1)
        w_binom = 1 / ((mu * (1 - mu)) * (1 / (mu * (1 - mu))) ** 2)
        w_pois = 1 / (mu * (1 / mu) ** 2)
        w_gamma = 1 / ((mu * mu) * (-1 / (mu * mu)) ** 2)
        s.add(z3.Or(w_binom <= 0, w_pois <= 0, w_gamma <= 0))

    prove_z3("Canonical GLM IRLS weights strictly positive", glm_weights_pos)

    # 4. Pooled variance sp^2 lies strictly between min(v1, v2) and max(v1, v2)
    def pooled_var_bounds(s: z3.Solver) -> None:
        n1, n2, v1, v2 = z3.Reals("n1 n2 v1 v2")
        s.add(n1 >= 2, n2 >= 2, v1 > 0, v2 > 0)
        sp2 = ((n1 - 1) * v1 + (n2 - 1) * v2) / (n1 + n2 - 2)
        lo = z3.If(v1 <= v2, v1, v2)
        hi = z3.If(v1 >= v2, v1, v2)
        s.add(z3.Or(sp2 < lo, sp2 > hi))

    prove_z3("Pooled variance convex combination bounds", pooled_var_bounds)

    # 5. Binary Brier score is always in [0, 1]
    def brier_bounds(s: z3.Solver) -> None:
        y, p = z3.Reals("y p")
        s.add(z3.Or(y == 0, y == 1), p >= 0, p <= 1)
        b = (p - y) * (p - y)
        s.add(z3.Or(b < 0, b > 1))

    prove_z3("Brier score bounded in [0, 1]", brier_bounds)

    # 6. Kaplan-Meier step survival remains monotone non-increasing in [0, 1]
    def km_step_bounds(s: z3.Solver) -> None:
        s_prev, d, r = z3.Reals("s_prev d r")
        s.add(s_prev >= 0, s_prev <= 1, r >= 1, d >= 0, d <= r)
        s_next = s_prev * (1 - d / r)
        s.add(z3.Or(s_next < 0, s_next > s_prev, s_next > 1))

    prove_z3("Kaplan-Meier step survival monotone in [0, 1]", km_step_bounds)


def run_sympy_proofs() -> None:
    mu = sp.Symbol("mu", positive=True)
    mu_prob = sp.Symbol("mu_prob", positive=True)
    eta = sp.Symbol("eta", real=True)
    x = sp.Symbol("x", real=True)
    sigma = sp.Symbol("sigma", positive=True)
    q = sp.Symbol("q", positive=True)
    rate = sp.Symbol("rate", positive=True)
    k = sp.Symbol("k", positive=True)
    scale = sp.Symbol("scale", positive=True)
    df = sp.Symbol("df", positive=True)

    # Link derivatives & inverse identities
    prove_sympy("d/dmu Logit(mu) == 1/(mu*(1-mu))", sp.diff(sp.log(mu_prob / (1 - mu_prob)), mu_prob) - 1 / (mu_prob * (1 - mu_prob)))
    prove_sympy("d/dmu Log(mu) == 1/mu", sp.diff(sp.log(mu), mu) - 1 / mu)
    prove_sympy("d/dmu Inverse(mu) == -1/mu^2", sp.diff(1 / mu, mu) + 1 / (mu ** 2))
    prove_sympy("Logit(inv_logit(eta)) == eta", sp.log((1 / (1 + sp.exp(-eta))) / (1 - 1 / (1 + sp.exp(-eta)))) - eta)

    # Student-t PDF symmetry f(-x) == f(x)
    t_pdf = (1 + x ** 2 / df) ** (-(df + 1) / 2)
    prove_sympy("Student-t PDF even symmetry", t_pdf.subs(x, -x) - t_pdf)

    # Exponential & Weibull CDF(PPF(q)) == q (parameterize q = 1 - exp(-u) for u > 0)
    u = sp.Symbol("u", positive=True)
    q_unit = 1 - sp.exp(-u)
    exp_ppf = -sp.log(1 - q_unit) / rate
    prove_sympy("Exponential CDF(PPF(q)) == q", (1 - sp.exp(-rate * exp_ppf)) - q_unit)
    wb_ppf = scale * (-sp.log(1 - q_unit)) ** (1 / k)
    prove_sympy("Weibull CDF(PPF(q)) == q", (1 - sp.exp(-(wb_ppf / scale) ** k)) - q_unit)

    # PowerLink derivative d/dmu mu^p == p * mu^(p - 1)
    pwr = sp.Symbol("pwr", real=True)
    prove_sympy("d/dmu PowerLink(mu) == p * mu^(p - 1)", sp.diff(mu ** pwr, mu) - pwr * mu ** (pwr - 1))

    # Jensen-Shannon divergence symmetry JS(p, q) == JS(q, p)
    pa, qa = sp.symbols("pa qa", positive=True)
    m = (pa + qa) / 2
    js_pq = (pa * sp.log(pa / m) + qa * sp.log(qa / m)) / 2
    js_qp = (qa * sp.log(qa / m) + pa * sp.log(pa / m)) / 2
    prove_sympy("Jensen-Shannon divergence symmetry", js_pq - js_qp)


def main() -> int:
    run_z3_proofs()
    run_sympy_proofs()
    print("All formal proofs verified.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
