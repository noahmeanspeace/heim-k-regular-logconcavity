"""Exact finite log-concavity certificate for k >= 30 and 26 <= n <= 5000.

Run with --write to generate the JSON files or --check to reproduce them.
All arithmetic uses Python integers. No third-party packages are required.
"""

import argparse
import hashlib
import json
import platform
from datetime import datetime, timezone
from pathlib import Path
from time import perf_counter


FIRST_K = 30
FIRST_N = 26
LAST_N = 5000
DEGREE = LAST_N + 1
CERTIFICATES = Path(__file__).resolve().parents[1] / "certificates"


def pentagonal_terms(limit):
    """Nonconstant terms (degree, sign) of Euler's product."""
    j = 1
    while (left := j * (3 * j - 1) // 2) <= limit:
        sign = -1 if j % 2 else 1
        yield left, sign
        right = left + j
        if right <= limit:
            yield right, sign
        j += 1


def ordinary_euler(limit):
    terms = list(pentagonal_terms(limit))
    p = [1] + [0] * limit
    for n in range(1, limit + 1):
        for shift, sign in terms:
            if shift > n:
                break
            p[n] -= sign * p[n - shift]
    return p


def regular_euler(p, k):
    """Multiply the ordinary series by the sparse Euler product at q**k."""
    limit = len(p) - 1
    result = p.copy()
    for degree, sign in pentagonal_terms(limit // k):
        shift = k * degree
        for n in range(shift, limit + 1):
            result[n] += sign * p[n - shift]
    return result


def coin_change(limit, k=None):
    """Build coefficients from permitted part sizes, with unlimited multiplicity."""
    ways = [1] + [0] * limit
    for part in range(1, limit + 1):
        if k is not None and part % k == 0:
            continue
        for total in range(part, limit + 1):
            ways[total] += ways[total - part]
    return ways


def remove_multiples_dp(ordinary, k):
    """Remove one permitted part size at a time from the coin-change counts.

    Before removing d, partitions that contain d correspond bijectively to
    partitions of n-d. Descending n preserves that previous count until used.
    """
    ways = ordinary.copy()
    for part in range(k, len(ways), k):
        for total in range(len(ways) - 1, part - 1, -1):
            ways[total] -= ways[total - part]
    return ways


def require_equal(first, second, case):
    if first != second:
        if len(first) != len(second):
            raise ValueError(f"{case}: lengths {len(first)} and {len(second)}")
        n = next(i for i, (a, b) in enumerate(zip(first, second)) if a != b)
        raise ValueError(f"{case}, n={n}: {first[n]} != {second[n]}")


def check_original_direct_dp():
    """Compare the original 79 by 301 rectangle, including the empty partition."""
    first_k, last_k, last_n = 2, 80, 300
    ordinary = ordinary_euler(last_n)
    compared = 0
    for k in range(first_k, last_k + 1):
        direct = coin_change(last_n, k)
        require_equal(regular_euler(ordinary, k), direct, f"original direct DP k={k}")
        if len(direct) != last_n + 1:
            raise ValueError(f"incomplete original direct DP row for k={k}")
        compared += len(direct)
    return {
        "k_inclusive": [first_k, last_k],
        "n_inclusive": [0, last_n],
        "coefficients_compared": compared,
        "mismatches": 0,
        "status": "PASS",
    }


def gap(p, n):
    return p[n] ** 2 - p[n - 1] * p[n + 1]


def witness(p, k, n):
    return dict(k=k, n=n, p_prev=p[n - 1], p_center=p[n], p_next=p[n + 1],
                delta=gap(p, n))


def compute():
    original_direct_dp = check_original_direct_dp()
    p = ordinary_euler(DEGREE)
    dp = coin_change(DEGREE)
    require_equal(p, dp, "ordinary coefficients")

    # The representative for the ordinary triple at center n is max(30, n+2).
    # Store each row as [n, number of representatives, least k at minimum, min].
    rows = [[n, 1, max(FIRST_K, n + 2), gap(p, n)]
            for n in range(FIRST_N, LAST_N + 1)]
    finite_count = 0
    finite_minimum = None
    ordinary_minimum = min(rows, key=lambda row: row[3]).copy()

    # Include both sides of the lower n and k boundaries, and all three
    # possibilities k=n, k=n+1 and k>n+1 at the upper endpoint.
    endpoints = {30: (25, 26, 27, 29, 30, 31, LAST_N),
                 LAST_N: (LAST_N,), DEGREE: (LAST_N,)}
    boundaries = []
    k29 = coin_change(DEGREE, 29)
    require_equal(regular_euler(p, 29), k29, "boundary k=29")
    boundaries.append(witness(k29, 29, 29))

    direct_limit = 201
    direct_full = (30, 31, LAST_N, DEGREE)
    for k in range(FIRST_K, DEGREE + 1):
        pk = regular_euler(p, k)
        require_equal(pk, remove_multiples_dp(dp, k), f"removal DP k={k}")
        if k in direct_full:
            require_equal(pk, coin_change(DEGREE, k), f"direct DP k={k}")
        elif k <= direct_limit:
            require_equal(pk[:direct_limit + 1], coin_change(direct_limit, k),
                          f"direct DP prefix k={k}")
        for n in endpoints.get(k, ()):
            boundaries.append(witness(pk, k, n))
        for n in range(max(FIRST_N, k - 1), LAST_N + 1):
            delta = gap(pk, n)
            row = rows[n - FIRST_N]
            row[1] += 1
            if delta < row[3] or (delta == row[3] and k < row[2]):
                row[2:] = [k, delta]
            if finite_minimum is None or delta < finite_minimum["delta"]:
                finite_minimum = witness(pk, k, n)
            finite_count += 1

    for n in (25, 26, 27, LAST_N):
        boundaries.append(witness(p, max(FIRST_K, n + 2), n))
    # Some small-n ordinary representatives above were already recorded for k=30.
    boundaries = {(w["n"], w["k"]): w for w in boundaries}
    for n, count, k_min, minimum in rows:
        if count != 1 + max(0, n + 2 - FIRST_K):
            raise ValueError(f"incomplete representative count at n={n}")
        if minimum <= 0:
            raise ValueError(f"strict positivity failed at n={n}, k={k_min}: {minimum}")
    n, _, k_min, _ = min(rows, key=lambda row: row[3])
    global_witness = witness(regular_euler(p, k_min), k_min, n)
    n_ord, _, k_ord, _ = ordinary_minimum
    summary = {
        "status": "PASS",
        "definition": "delta = p_k(n)^2 - p_k(n-1)*p_k(n+1); parts divisible by k are forbidden",
        "domain": {"k_min": FIRST_K, "k_upper_bound": None, "n_first": FIRST_N,
                   "n_last": LAST_N, "coefficient_degree": DEGREE},
        "representatives": "30 <= k <= n+1 individually; max(30,n+2) represents all larger admissible k at that n",
        "individual_k_centers": finite_count,
        "ordinary_tail_centers": len(rows),
        "total_representative_centers": finite_count + len(rows),
        "negative_representatives": 0,
        "zero_representatives": 0,
        "minimum": global_witness,
        "minimum_individual_k_centers": finite_minimum,
        "minimum_ordinary_tail_centers": witness(p, k_ord, n_ord),
        "centers_attaining_global_minimum": [r[0] for r in rows if r[3] == global_witness["delta"]],
        "independent_dp": {
            "original_direct_permitted_part_dp": original_direct_dp,
            "ordinary_coefficients_compared": len(dp),
            "removal_dp_k_inclusive": [FIRST_K, DEGREE],
            "removal_dp_degree_inclusive": [0, DEGREE],
            "removal_dp_coefficients_compared": (DEGREE - FIRST_K + 1) * len(dp),
            "direct_permitted_part_dp_k_through_degree_5001": [29, *direct_full],
            "direct_permitted_part_dp_all_k_30_through_201_at_least_through_degree": direct_limit,
        },
        "boundary_witnesses": [w for _, w in sorted(boundaries.items())],
    }
    return summary, rows


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def encode_certificates(summary, rows):
    # One physical line per center keeps the row table easy to inspect and diff.
    body = ',\n'.join('    ' + json.dumps(row) for row in rows)
    row_data = ('{\n  "columns": ["n", "representatives", "least_minimizing_k", '
                '"minimum_delta"],\n  "rows": [\n' + body + '\n  ]\n}\n').encode()
    summary["rows_sha256"] = sha256(row_data)
    return {
        "finite_baseline.json": (json.dumps(summary, indent=2) + "\n").encode(),
        "finite_rows.json": row_data,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true", help="generate both JSON certificates")
    mode.add_argument("--check", action="store_true", help="recompute and compare both files byte for byte")
    parser.add_argument("--cert-dir", type=Path, default=CERTIFICATES)
    args = parser.parse_args()
    start = perf_counter()
    print(f"{datetime.now(timezone.utc).isoformat()}  {platform.python_implementation()} "
          f"{platform.python_version()}  {platform.system()} {platform.machine()}", flush=True)
    summary, rows = compute()
    files = encode_certificates(summary, rows)
    if args.write:
        args.cert_dir.mkdir(parents=True, exist_ok=True)
    for name, data in files.items():
        path = args.cert_dir / name
        if args.write:
            path.write_bytes(data)
        elif path.read_bytes() != data:
            raise SystemExit(f"FAIL: regenerated {name} differs from saved file")
        print(f"{sha256(data)}  {name}")
    action = "generated" if args.write else "matched byte for byte"
    original = summary["independent_dp"]["original_direct_permitted_part_dp"]
    print(f"Original direct permitted-part DP: {original['coefficients_compared']} "
          f"coefficients compared, {original['mismatches']} mismatches")
    print(f"PASS: {len(files)} certificates {action}; "
          f"{summary['total_representative_centers']} representatives; "
          f"minimum {summary['minimum']['delta']}; {perf_counter() - start:.2f} s")


if __name__ == "__main__":
    main()
