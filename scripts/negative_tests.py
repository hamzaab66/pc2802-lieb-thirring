"""Adversarial negative tests confirming every verifier rejects corrupted certificates.

Mutates copies of the certificates in temporary files / in-memory objects and
asserts that each verifier fails loudly with AssertionError.
"""

import copy
import json
import sys
import tempfile
from pathlib import Path
from flint import fmpq as R

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "proof"))

import cubic
import groups
import nash
import townes


def expect_fail(name, fn):
    try:
        fn()
    except AssertionError as exc:
        print(f"  [PASS] {name} rejected as expected ({type(exc).__name__})")
        return
    raise RuntimeError(f"NEGATIVE TEST FAILED: {name} did NOT raise AssertionError!")


def run_all():
    print("Running adversarial negative tests on PC-2802 verifiers...")
    data = ROOT / "data"

    # 1. Corrupt cubic_3d Gram matrix entry -> must fail orbit or PD check
    c3 = json.loads((data / "cubic_3d.json").read_text())
    c3_bad_gram = copy.deepcopy(c3)
    c3_bad_gram["blocks"][0]["gram"][0][0] -= 1
    expect_fail("cubic_3d perturbed Gram entry", lambda: cubic.verify_entry(c3_bad_gram))

    # 2. Corrupt cubic_3d c2 target downward -> must fail orbit residual check
    c3_bad_c2 = copy.deepcopy(c3)
    c3_bad_c2["c2"] = "350/100"
    expect_fail("cubic_3d lowered c2=3.50", lambda: cubic.verify_entry(c3_bad_c2))

    # 3. Violate trace-class guard in complement block 1-p -> must fail guard assertion
    c3_bad_guard = copy.deepcopy(c3)
    c3_bad_guard["blocks"][1]["basis"][0] = [[1, "", ""]]
    expect_fail("cubic_3d trace-class guard violation", lambda: cubic.verify_entry(c3_bad_guard))

    # 4. Corrupt groups_3d J upward beyond true minimum -> must fail panel check
    with tempfile.TemporaryDirectory() as td:
        tdp = Path(td)
        g3 = json.loads((data / "groups_3d.json").read_text())
        g3["J"] = "99000/100000"  # 0.990 > true min 0.98946
        (tdp / "groups_3d.json").write_text(json.dumps(g3))
        expect_fail("groups_3d inflated J=0.990", lambda: groups.certify(tdp))

    # 5. Corrupt nash.json kappa upward beyond classical limit -> must fail Arb Taylor check
    if (data / "nash.json").exists():
        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)
            nj = json.loads((data / "nash.json").read_text())
            nj["kappa"] = "3.372945"  # > kappa_cl = 3.3729404
            (tdp / "nash.json").write_text(json.dumps(nj))
            expect_fail("nash inflated kappa=3.372945", lambda: nash.certify(tdp / "nash.json"))

    # 6. Corrupt townes_2d with non-positive exponent -> must fail positivity assertion
    with tempfile.TemporaryDirectory() as td:
        tdp = Path(td)
        tj = json.loads((data / "townes_2d.json").read_text())
        tj["exponents"][0] = 0
        (tdp / "townes_2d.json").write_text(json.dumps(tj))
        expect_fail("townes_2d zero exponent", lambda: townes.certify(tdp))

    print("ALL NEGATIVE TESTS PASSED: every corrupted certificate was strictly rejected.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    run_all()
