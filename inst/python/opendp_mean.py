"""Local OpenDP coordinate means; private input is read only from stdin.

No user-defined stability maps. Each fixed-size coordinate mean is built from
OpenDP's clamp/mean/Laplace chain and checked at symmetric distance two (one
replacement). Basic composition protects a whole vector-valued patient record.
Feature opt-ins and the exact OpenDP version are returned, not hidden.
"""
import importlib.metadata
import json
import math
import sys


def main():
    import opendp.prelude as dp

    payload = json.load(sys.stdin)
    if payload.get("allow_contrib", False):
        dp.enable_features("contrib")
    values = payload["values"]
    n = int(payload["public_n"])
    bound = float(payload["bound"])
    epsilon = float(payload["epsilon"])
    if n < 1 or len(values) != n or not values:
        raise ValueError("Fixed public cohort size mismatch")
    q = len(values[0])
    if not q or any(len(row) != q for row in values):
        raise ValueError("Coefficient matrix is not rectangular")
    if not math.isfinite(bound) or bound <= 0 or not math.isfinite(epsilon) or epsilon <= 0:
        raise ValueError("Invalid public bounds/budget")
    if any(not math.isfinite(float(v)) for row in values for v in row):
        raise ValueError("Nonfinite private coefficient input")
    per_coordinate = epsilon / q / (1.0 + 1e-12)
    space = (
        dp.vector_domain(dp.atom_domain(T=float, nan=False), size=n),
        dp.symmetric_distance(),
    )
    transform = dp.t.make_clamp(*space, bounds=(-bound, bound)) >> dp.t.then_mean()
    measurement = dp.binary_search_chain(
        lambda scale: transform >> dp.m.then_laplace(scale),
        d_in=2,
        d_out=per_coordinate,
    )
    if not measurement.check(2, per_coordinate):
        raise RuntimeError("OpenDP relation check failed")
    checked_epsilon = float(measurement.map(2)) * q
    if checked_epsilon > epsilon:
        raise RuntimeError("Composed checked bound exceeds declared epsilon")
    means = [measurement([float(row[j]) for row in values]) for j in range(q)]
    if any(not math.isfinite(v) for v in means):
        raise RuntimeError("Nonfinite private output")
    json.dump({
        "means": means,
        "checked_epsilon": checked_epsilon,
        "replace_one_distance": 2,
        "coordinates": q,
        "opendp_version": importlib.metadata.version("opendp"),
        "contrib_enabled": bool(payload.get("allow_contrib", False)),
        "relation_checked": True,
    }, sys.stdout, allow_nan=False)
    sys.stdout.write("\n")


if __name__ == "__main__":
    main()
