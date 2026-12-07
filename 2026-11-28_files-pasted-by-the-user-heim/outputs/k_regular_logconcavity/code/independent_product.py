"""Rebuild the finite k-regular partition certificate using Python integers.

Run with no arguments to write ../certificates/independent_product.json.
Run with --check to recompute the result and compare the exact file bytes.
Requires only Python 3.8+ and its standard library.
"""

import argparse
import hashlib
import json
import os
from pathlib import Path
import sys
from tempfile import NamedTemporaryFile


N_MIN = 26
N_MAX = 5000
K_MIN = 30
DEGREE = N_MAX + 1
REFERENCE_TRIANGLE_COUNT = 12_362_878
DESTINATION = (Path(__file__).resolve().parents[1]
               / "certificates" / "independent_product.json")


def ordinary_partitions():
    p = [1] + [0] * DEGREE
    updates = 0
    for part in range(1, DEGREE + 1):
        # Ascending degree allows this part to appear any number of times.
        for m in range(part, DEGREE + 1):
            p[m] += p[m - part]
        updates += DEGREE + 1 - part
    return p, updates


def product_row(p, k):
    a = p.copy()
    degree = len(p) - 1
    factors = subtractions = 0
    for multiple in range(k, degree + 1, k):
        # Descending degree reads the old coefficient in (1-q^multiple)*a.
        for m in range(degree, multiple - 1, -1):
            a[m] -= a[m - multiple]
        factors += 1
        subtractions += degree + 1 - multiple
    return a, factors, subtractions


def witness(a, n, k=None):
    left, center, right = a[n - 1:n + 2]
    result = {
        "n": n,
        "a_n_minus_1": str(left),
        "a_n": str(center),
        "a_n_plus_1": str(right),
        "delta": str(center * center - left * right),
    }
    if k is not None:
        result["k"] = k
    return result


class DeterminantScan:
    def __init__(self):
        self.positive = self.zero = self.negative = 0
        self.minimum = None
        self.minimum_witness = None
        self.minimum_occurrences = 0
        self.first_nonpositive = None
        self.digest = hashlib.sha256()

    def scan(self, a, first_n, last_n, k=None):
        encoded = bytearray()
        for n in range(first_n, last_n + 1):
            delta = a[n] * a[n] - a[n - 1] * a[n + 1]
            if delta > 0:
                self.positive += 1
            else:
                if delta == 0:
                    self.zero += 1
                else:
                    self.negative += 1
                if self.first_nonpositive is None:
                    self.first_nonpositive = witness(a, n, k)
            if self.minimum is None or delta < self.minimum:
                self.minimum = delta
                self.minimum_witness = witness(a, n, k)
                self.minimum_occurrences = 1
            elif delta == self.minimum:
                self.minimum_occurrences += 1
            encoded.extend(str(delta).encode("ascii"))
            encoded.append(10)
        self.digest.update(encoded)

    def report(self):
        return {
            "checks": self.positive + self.zero + self.negative,
            "positive": self.positive,
            "zero": self.zero,
            "negative": self.negative,
            "minimum_witness": self.minimum_witness,
            "minimum_occurrences": self.minimum_occurrences,
            "first_nonpositive": self.first_nonpositive,
            "sha256_deltas": self.digest.hexdigest(),
        }


def build_certificate():
    p, additions = ordinary_partitions()
    ordinary = DeterminantScan()
    ordinary.scan(p, N_MIN, N_MAX)
    triangle = DeterminantScan()
    boundary_pairs = {
        K_MIN: (K_MIN - 1, K_MIN, K_MIN + 1, N_MAX),
        N_MAX: (N_MAX,),
        DEGREE: (N_MAX,),
    }
    boundary_values = []
    rows = factors = subtractions = 0
    for k in range(K_MIN, DEGREE + 1):
        a, row_factors, row_subtractions = product_row(p, k)
        rows += 1
        factors += row_factors
        subtractions += row_subtractions
        # The first excluded partition is [k], followed by [k, 1].
        if a[:k] != p[:k] or a[k] != p[k] - 1:
            raise ArithmeticError(f"First excluded part check failed for k={k}")
        if k < DEGREE and a[k + 1] != p[k + 1] - 1:
            raise ArithmeticError(f"Coefficient at k+1 failed for k={k}")
        triangle.scan(a, max(N_MIN, k - 1), N_MAX, k)
        for n in boundary_pairs.get(k, ()):
            boundary_values.append(witness(a, n, k))

    regular_result = triangle.report()
    ordinary_result = ordinary.report()
    # Count by n as a cross-check on loops that enumerate the triangle by k.
    count_by_n = sum(max(0, n + 2 - K_MIN) for n in range(N_MIN, N_MAX + 1))
    if regular_result["checks"] != count_by_n or count_by_n != REFERENCE_TRIANGLE_COUNT:
        raise ArithmeticError("Triangular coverage count mismatch")
    if ordinary_result["checks"] != N_MAX - N_MIN + 1:
        raise ArithmeticError("Ordinary coverage count mismatch")

    below_k = K_MIN - 1
    below_row, _, _ = product_row(p[:below_k + 2], below_k)
    return {
        "domain": {
            "n_min": N_MIN,
            "n_max": N_MAX,
            "k_min": K_MIN,
            "degree_inclusive": DEGREE,
            "triangle": "26 <= n <= 5000 and 30 <= k <= n+1",
            "ordinary_tail": "For each n, k >= max(30,n+2) excludes no part through n+1.",
        },
        "method": {
            "ordinary": "Starting at [1,0,...], add the coefficient at m-part to m in ascending degree for each part 1 through 5001.",
            "regular": "For each k copy p, then multiply by (1-q^d) for d=k,2k,... <= 5001 by subtracting the coefficient at m-d from m in descending degree.",
            "delta": "a(n)^2 - a(n-1)*a(n+1)",
            "arithmetic": "Python arbitrary-precision integers. Witness coefficients and determinants are stored as decimal strings.",
            "digest_encoding": "Hash the ASCII decimal determinant followed by one LF for every check. The ordinary scan increases n. The triangular scan increases k, then n within each k.",
        },
        "work": {
            "ordinary_coefficient_additions": additions,
            "regular_product_rows": rows,
            "regular_binomial_factors": factors,
            "regular_coefficient_subtractions": subtractions,
        },
        "coverage": {
            "reference_triangle_count": REFERENCE_TRIANGLE_COUNT,
            "triangle_count_by_n": count_by_n,
            "triangle_count_formula": "sum(n-28 for n=29..5000) = 4972*4973/2",
            "total_determinant_checks": regular_result["checks"] + ordinary_result["checks"],
        },
        "ordinary": ordinary_result,
        "triangle": regular_result,
        "boundaries": {
            "ordinary": [witness(p, n) for n in (N_MIN, K_MIN - 2, K_MIN - 1, N_MAX)],
            "triangle": boundary_values,
            "immediately_below_n_min_outside_counts": witness(p, N_MIN - 1),
            "immediately_below_k_min_outside_counts": witness(below_row, below_k, below_k),
        },
        "strict_log_concavity_everywhere_in_domain": (
            regular_result["positive"] == count_by_n
            and ordinary_result["positive"] == N_MAX - N_MIN + 1
        ),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="compare with the existing JSON")
    args = parser.parse_args()
    result = build_certificate()
    data = (json.dumps(result, indent=2, ensure_ascii=True) + "\n").encode("ascii")
    if args.check:
        if not DESTINATION.is_file() or DESTINATION.read_bytes() != data:
            sys.exit(f"Replay mismatch or missing certificate: {DESTINATION}")
        print(f"Verified byte-for-byte: {DESTINATION}")
    else:
        DESTINATION.parent.mkdir(parents=True, exist_ok=True)
        # Replacement occurs only after a complete JSON file has been closed.
        with NamedTemporaryFile(dir=DESTINATION.parent, delete=False) as stream:
            temporary = Path(stream.name)
        try:
            temporary.write_bytes(data)
            os.replace(temporary, DESTINATION)
        finally:
            temporary.unlink(missing_ok=True)
        print(f"Wrote {DESTINATION}")
    print(f"Triangular checks: {result['triangle']['checks']:,}. "
          f"Ordinary checks: {result['ordinary']['checks']:,}.")
    if not result["strict_log_concavity_everywhere_in_domain"]:
        sys.exit("A nonpositive determinant was found.")


if __name__ == "__main__":
    main()
