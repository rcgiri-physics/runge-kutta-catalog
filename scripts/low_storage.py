"""Low-storage Runge-Kutta methods: unfold each one to Butcher form and re-check it (data/low_storage.jsonl).

A low-storage method is stored as the few coefficients its update loop needs (2N: Williamson; 2C; 3S*, 3Sp and
3SpFSAL: Ketcheson; 2R+ to 5R+: Kennedy, Carpenter and Lewis), not as a Butcher table, so the order conditions
cannot be applied directly. `unfold` runs a port of the library's update loop on symbolic vectors: each vector is
its coefficients on (y0, h k1, h k2, ...), and every call of f records its argument as a row of A and its time as a
node. The result is the Butcher table (A, b, c) the code actually uses, with c as the code evaluates it, plus the
weights of the error estimate where the method has one. No conversion formula is typed by hand. For 2N methods
the table is also built with physverify.butcher.from_low_storage, an independent implementation.

For each record this script (1) evaluates the coefficients from the strings printed in the library (50 digits),
(2) unfolds them and compares with the stored table, (3) for 2N methods compares with from_low_storage,
(4) recomputes the order (physverify.butcher.tableau_order), the largest difference between c and the row sums of A,
and the order of the embedded solution b - e, and (5) runs physverify.butcher.check_tableau with the library's claim
and c as the code uses it; the verdict must match the record.

    pip install -r requirements.txt
    python scripts/low_storage.py
"""
import ast
import json
import re
import sys
from pathlib import Path

import mpmath as mp
import numpy as np
from physverify.butcher import check_tableau, from_low_storage, tableau_order

mp.mp.dps = 50
ROOT = Path(__file__).resolve().parent.parent
TOL = 1e-8


def value(s):
    """A coefficient as printed in Julia (numbers, + - * /, //, BigInt(...), big"...", parentheses) at 50 digits."""
    e = re.sub(r'big"([^"]+)"', r"\1", s)
    while True:
        e2 = re.sub(r"(Int128|BigInt|BigFloat|Float64)\(([^()]*)\)", r"(\2)", e)
        if e2 == e:
            break
        e = e2
    e = e.replace("//", "/")

    def ev(n):
        if isinstance(n, ast.Expression):
            return ev(n.body)
        if isinstance(n, ast.Constant) and isinstance(n.value, (int, float)):
            return mp.mpf(ast.get_source_segment(e, n))
        if isinstance(n, ast.UnaryOp) and isinstance(n.op, (ast.USub, ast.UAdd)):
            return -ev(n.operand) if isinstance(n.op, ast.USub) else ev(n.operand)
        if isinstance(n, ast.BinOp):
            a, b = ev(n.left), ev(n.right)
            ops = {ast.Add: lambda: a + b, ast.Sub: lambda: a - b, ast.Mult: lambda: a * b, ast.Div: lambda: a / b,
                   ast.Pow: lambda: a ** b}
            if type(n.op) in ops:
                return ops[type(n.op)]()
        raise ValueError(f"unsupported coefficient expression: {s!r}")
    return ev(ast.parse(e.strip(), mode="eval"))


def _val(x):
    return [value(v) for v in x] if isinstance(x, list) else value(x)


class _Rec:
    """Records every call of f: its argument (a stage row) and its time (a node)."""

    def __init__(self, n):
        self.n, self.rows, self.c = n, [], []

    def vec(self, i=None):
        v = [mp.mpf(0)] * self.n
        if i is not None:
            v[i] = mp.mpf(1)
        return v

    def f(self, x, c):
        self.rows.append(x)
        self.c.append(c)
        return self.vec(len(self.rows))  # h k of the new stage


def _add(*vs):
    return [mp.fsum(t) for t in zip(*vs)]


def _sc(a, v):
    return [a * x for x in v]


def unfold(form, args):
    """Butcher table (A, b, c, e) of one method; `args` are the constructor's arguments in order (strings or lists).

    Ports of the ConstantCache `perform_step!` loops of OrdinaryDiffEq.jl's OrdinaryDiffEqLowStorageRK
    (low_storage_rk_perform_step.jl). e is the error-estimate combination (None if the method has none).
    """
    a = [_val(x) for x in args]
    n = max(len(x) for x in a if isinstance(x, list)) + 4
    R = _Rec(n)
    y0 = R.vec(0)
    R.rows.append(y0)
    R.c.append(mp.mpf(0))
    k1 = R.vec(1)  # first stage: f(y0, t)
    e = None
    if form == "LowStorageRK2NConstantCache":
        A2, B1, B2, c2 = a
        tmp = k1
        u = _add(y0, _sc(B1, tmp))
        for i in range(len(A2)):
            k = R.f(u, c2[i])
            tmp = _add(_sc(A2[i], tmp), k)
            u = _add(u, _sc(B2[i], tmp))
    elif form == "LowStorageRK2CConstantCache":
        A2, B1, B2, c2 = a
        k = k1
        u = _add(y0, _sc(B1, k))
        for i in range(len(A2)):
            k = R.f(_add(u, _sc(A2[i], k)), c2[i])
            u = _add(u, _sc(B2[i], k))
    elif form.startswith("LowStorageRK3S"):
        g1, g2, g3, d2, b1, b2, c2 = a[:7]
        tmp = y0
        u = _add(tmp, _sc(b1, k1))
        ut = _sc(a[7], k1) if len(a) > 7 else None
        for i in range(len(g1)):
            k = R.f(u, c2[i])
            tmp = _add(tmp, _sc(d2[i], u))
            u = _add(_sc(g1[i], u), _sc(g2[i], tmp), _sc(g3[i], y0), _sc(b2[i], k))
            if ut is not None:
                ut = _add(ut, _sc(a[8][i], k))
        if len(a) > 9:  # FSAL: one more evaluation at the end of the step
            k = R.f(u, mp.mpf(1))
            ut = _add(ut, _sc(a[9], k))
        e = ut
    elif re.fullmatch(r"LowStorageRK[2-5]RPConstantCache", form):
        r = int(form[len("LowStorageRK")])
        A = a[:r - 1]
        Bl, Bhl, Bi, Bhi, Ci = a[r - 1:]
        k, u = k1, y0
        us, fs, err = [y0] * r, [R.vec()] * r, R.vec()
        for i in range(len(Bi)):
            err = _add(err, _sc(Bi[i] - Bhi[i], k))
            g = _add(us[r - 1] if r > 2 else u, _sc(A[0][i], k), *[_sc(A[j][i], fs[j + 1]) for j in range(1, r - 1)])
            u = _add(u, _sc(Bi[i], k))
            if r > 2:
                fs = [None, None, k] + fs[2:-1]
                us = [None, u] + us[1:-1]
            k = R.f(g, Ci[i])
        err = _add(err, _sc(Bl - Bhl, k))
        u = _add(u, _sc(Bl, k))
        e = err
    else:
        raise ValueError(f"unknown low-storage form {form}")
    s = len(R.rows)
    if any(abs(row[0] - 1) > mp.mpf("1e-12") for row in R.rows) or abs(u[0] - 1) > mp.mpf("1e-12"):
        raise ValueError("a stage or the solution does not start from y0 with weight 1")
    A = [[row[j + 1] for j in range(s)] for row in R.rows]
    return A, [u[j + 1] for j in range(s)], list(R.c), None if e is None else [e[j + 1] for j in range(s)]


def fl(v):
    return np.array([[float(x) for x in r] for r in v]) if v and isinstance(v[0], list) else np.array([float(x) for x in v])


def measure(A, b, c, e, claimed):
    """Everything the record stores about one unfolded table (double precision, physverify)."""
    Af, bf, cf = fl(A), fl(b), fl(c)
    top = max(claimed + 1, 2)
    rec = {"order": tableau_order(Af, bf, max_order=top, tol=TOL),
           "nodes_deviation": float(max(abs(mp.fsum(r) - ci) for r, ci in zip(A, c))),
           "embedded_order": None, "error_weights_sum": None}
    if e is not None:
        rec["error_weights_sum"] = float(mp.fsum(e))
        rec["embedded_order"] = tableau_order(Af, bf - fl(e), max_order=top, tol=TOL)
    res = check_tableau(Af, bf, cf, claimed=claimed, label="")
    rec["verdict"] = res.status.name if hasattr(res.status, "name") else str(res.status)
    return rec


def strs(v, digits=34):
    return [strs(x, digits) for x in v] if isinstance(v, list) else mp.nstr(v, digits, min_fixed=-mp.inf, max_fixed=mp.inf)


def main():
    rows = [json.loads(l) for l in open(ROOT / "data/low_storage.jsonl", encoding="utf-8")]
    bad = 0
    for t in rows:
        problems = []
        A, b, c, e = unfold(t["form"], [x["value"] for x in t["coefficients_as_printed"]])
        stored = t["butcher"]
        for name, got, want in (("A", A, stored["A"]), ("b", b, stored["b"]), ("c", c, stored["c"])):
            d = max(abs(x - value(y)) for gr, wr in ([(got, want)] if name != "A" else zip(got, want))
                    for x, y in zip(gr, wr))
            if d > mp.mpf("1e-30"):
                problems.append(f"{name} differs from the record by {mp.nstr(d, 3)}")
        if t["form"] == "LowStorageRK2NConstantCache":
            A2, B1, B2, c2 = [_val(x["value"]) for x in t["coefficients_as_printed"]]
            Aw, bw, cw = from_low_storage([0.0] + [float(x) for x in A2], [float(B1)] + [float(x) for x in B2])
            d = max(np.abs(Aw - fl(A)).max(), np.abs(bw - fl(b)).max())
            if d > 1e-13:
                problems.append(f"from_low_storage differs from the unfolded table by {d:.1e}")
        got = measure(A, b, c, e, t["claim"]["order"])
        for k in ("order", "embedded_order", "verdict"):
            if got[k] != t[k]:
                problems.append(f"{k} {got[k]} (record {t[k]})")
        if abs(got["nodes_deviation"] - t["nodes_deviation"]) > 1e-12 + 1e-9 * t["nodes_deviation"]:
            problems.append(f"nodes deviation {got['nodes_deviation']:.2e} (record {t['nodes_deviation']:.2e})")
        if problems:
            bad += 1
            print(f"NOT REPRODUCED {t['id']} {t['method']} ({t['version'][:7]}): " + "; ".join(problems))
    print(f"{len(rows) - bad} reproduced, {bad} not reproduced of {len(rows)} low-storage tables")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
