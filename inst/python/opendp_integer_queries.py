"""Private local transport for bounded, fixed-size integer queries.

Only relation-checked OpenDP noise is sampled. Public sensitivity must be the
diameter of one complete unit's integer contribution. No source sums, seeds,
identifiers, exception details or private diagnostics are returned.
"""
import importlib.metadata
import json
import math
import sys


def release(request):
    import opendp.prelude as dp
    if request.get('allow_contrib') is not True:
        raise ValueError('Explicit contrib opt-in is required by this backend')
    dp.enable_features('contrib')
    jobs = request['queries']
    total = float(request['epsilon'])
    if not jobs or not math.isfinite(total) or total <= 0:
        raise ValueError('Invalid public budget')
    allocations = [float(j['epsilon']) for j in jobs]
    if any(not math.isfinite(e) or e <= 0 for e in allocations) or math.fsum(allocations) > total:
        raise ValueError('Invalid component composition')
    cache = {}
    results = []
    for job, epsilon in zip(jobs, allocations):
        raw = job['sum']; diameter = job['diameter']; count = job['public_n']
        if any(type(v) not in (int, float) or not math.isfinite(v) or int(v) != v
               for v in (raw, diameter, count)):
            raise ValueError('Exact integer transport required')
        raw, diameter, count = int(raw), int(diameter), int(count)
        if count < 2 or not 0 < diameter <= 10**9 or not 0 <= raw <= count * diameter or count * diameter >= 2**51:
            raise ValueError('Outside declared bounded integer domain')
        key = (diameter, epsilon)
        if key not in cache:
            scale = math.nextafter(diameter / epsilon * (1 + 1e-12), math.inf)
            mechanism = dp.m.make_laplace(dp.atom_domain(T='i64'), dp.absolute_distance(T='i64'), scale=scale)
            if not mechanism.check(d_in=diameter, d_out=epsilon):
                raise ValueError('Component privacy relation failed')
            cache[key] = (mechanism, scale, mechanism.map(diameter))
        mechanism, scale, checked = cache[key]
        results.append({'value': mechanism(raw), 'scale': scale,
                        'checked_epsilon': checked, 'relation_checked': True})
    cost = math.fsum(r['checked_epsilon'] for r in results)
    if cost > total:
        raise ValueError('Composition exceeds public budget')
    return {'queries': results, 'checked_epsilon': cost,
            'opendp_version': importlib.metadata.version('opendp'),
            'contrib_enabled': True, 'relation_checked': True}


if __name__ == '__main__':
    try:
        result = release(json.load(sys.stdin))
        json.dump(result, sys.stdout, allow_nan=False)
    except Exception:
        sys.stderr.write('Private query failed; no release returned.\n')
        sys.exit(1)
