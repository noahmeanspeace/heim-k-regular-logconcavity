"""Replay the computational evidence for the main theorem using the standard library."""
import json
from pathlib import Path
import subprocess
import sys

from arc_bounds import verify
from finite_verify import gap, ordinary_euler


def main():
    code_dir = Path(__file__).resolve().parent
    certificates = code_dir.parent / "certificates"
    arc = verify()
    saved = json.loads((certificates / "arc_bounds.json").read_text(encoding="utf-8"))
    if arc != saved:
        raise ValueError("Rational bounds differ from the saved certificate")
    print("Analytic margin > " + arc["reported_margin_lower"], flush=True)

    ordinary = ordinary_euler(26)
    failures = [n for n in range(1, 26) if gap(ordinary, n) < 0]
    if failures != list(range(1, 26, 2)):
        raise ValueError("Exceptional centers below 26 differ")
    print("Exceptions below 26: " + ", ".join(map(str, failures)), flush=True)

    for script in ("finite_verify.py", "independent_product.py"):
        subprocess.run([sys.executable, "-B", str(code_dir / script), "--check"],
                       check=True)

    first = json.loads((certificates / "finite_baseline.json").read_text(encoding="utf-8"))
    second = json.loads((certificates / "independent_product.json").read_text(encoding="utf-8"))
    if not (first["individual_k_centers"] == second["triangle"]["positive"] == 12362878
            and first["ordinary_tail_centers"] == second["ordinary"]["positive"] == 4975):
        raise ValueError("Sign totals disagree")
    if not (first["domain"]["n_first"] == 26
            and first["domain"]["k_min"] == 30
            and first["domain"]["n_last"] + 1 >= arc["analytic_n_min"]):
        raise ValueError("The finite and analytic ranges do not cover the claimed domain")
    print("PASS: both finite computations and all rational arc bounds reproduced.")


if __name__ == "__main__":
    main()
