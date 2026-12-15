"""Check the provenance of the pulse benchmark inside a full replay receipt.

From the repository root, pass one or more full JSON receipts as arguments.
No repository files are changed.
"""
import hashlib
import json
from pathlib import Path
import sys


def verify_receipt(path):
    record = json.loads(path.read_text())
    if record["mode"] != "full" or record["status"] != "PASS":
        raise ValueError("Pass a full successful replay")
    benchmark = record["numerical_results"]["benchmark"]
    review = record["numerical_results"]["separate_review"]
    digest = hashlib.sha256((json.dumps(benchmark, indent=2) + "\n").encode()).hexdigest()
    [stage] = [s for s in record["stages"]
               if s["script"].endswith("/fermion_portal/independent_review.py")]
    [bench] = [s for s in record["stages"]
               if s["script"].endswith("/fermion_portal/benchmark.py")]
    if stage["exit_code"] or bench["exit_code"]:
        raise ValueError("One or both pulse stages failed")
    if not all(benchmark["software"][key] == record["environment"][key]
               for key in ("python", "numpy", "scipy")):
        raise ValueError("Pulse benchmark software differs from the replay environment")
    if review["benchmark_results_sha256"] != digest:
        raise ValueError("Radau used different benchmark data")
    if json.loads(stage["stdout"]) != review:
        raise ValueError("Radau stdout differs from the embedded result")
    return digest


if __name__ == "__main__":
    if not sys.argv[1:]:
        raise SystemExit("Supply at least one full replay receipt")
    for name in sys.argv[1:]:
        print(name, verify_receipt(Path(name)))
