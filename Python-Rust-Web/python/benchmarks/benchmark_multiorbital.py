#!/usr/bin/env python3
"""Standalone benchmark and exactness-verification script for MagneticTB.

Uses only MagneticTB's built-in MSG catalog (`MSG`, `Wyckoff`, `prepare_model`)
so timings, peak memory, and exact canonical hashes can be reproduced without
external files or third-party dependencies.

Usage:
    # 1. Capture baseline on upstream main:
    python benchmark_multiorbital.py --save baseline.json

    # 2. Verify exact parity and measure speedup on a patched build:
    python benchmark_multiorbital.py --compare baseline.json
"""

from __future__ import annotations

import argparse
import hashlib
import json
import platform
import subprocess
import sys
import time
from fractions import Fraction
from typing import Any, Dict, List, Optional

try:
    import resource
except ImportError:
    resource = None  # type: ignore[assignment]

import magnetictb as mtb
from magnetictb import MSG, Wyckoff

S_ORBS = ("sup", "sdn")
P_ORBS = ("pxup", "pxdn", "pyup", "pydn", "pzup", "pzdn")
T2G_ORBS = ("dxyup", "dxydn", "dyzup", "dyzdn", "dxzup", "dxzdn")
D_ORBS = T2G_ORBS + ("dx2-y2up", "dx2-y2dn", "dz2up", "dz2dn")
SPD_ORBS = S_ORBS + P_ORBS + D_ORBS
SPT2G_ORBS = S_ORBS + P_ORBS + T2G_ORBS

SQRT3 = mtb.sqrt(3)
BCC_LATTICE = (
    (Fraction(-1, 2), Fraction(1, 2), Fraction(1, 2)),
    (Fraction(1, 2), Fraction(-1, 2), Fraction(1, 2)),
    (Fraction(1, 2), Fraction(1, 2), Fraction(-1, 2)),
)
FCC_LATTICE = (
    (0, Fraction(1, 2), Fraction(1, 2)),
    (Fraction(1, 2), 0, Fraction(1, 2)),
    (Fraction(1, 2), Fraction(1, 2), 0),
)
TETRAG_LATTICE = (
    (Fraction(9, 2), 0, 0),
    (0, Fraction(9, 2), 0),
    (0, 0, Fraction(31, 10)),
)
HEX_P_LATTICE = (
    (1, 0, 0),
    (Fraction(-1, 2), SQRT3 / 2, 0),
    (0, 0, Fraction(4, 3)),
)
TRIG_R_LATTICE = (
    (SQRT3 / 2, Fraction(1, 2), 1),
    (-SQRT3 / 2, Fraction(1, 2), 1),
    (0, -1, 1),
)

BENCHMARK_MODELS: Dict[str, Dict[str, Any]] = {
    "ruo2_dxy_s3": {
        "label": "RuO2 (dxy, 4 orb, 3 shells)",
        "bns": (136, 499),
        "lattice": TETRAG_LATTICE,
        "wyckoff": Wyckoff("a"),
        "orbitals": ("dxyup", "dxydn"),
        "max_shell": 3,
    },
    "bcc_fe_d_s2": {
        "label": "bcc Fe (d, 10 orb, 2 shells)",
        "bns": (139, 537),
        "lattice": BCC_LATTICE,
        "wyckoff": Wyckoff("a"),
        "orbitals": D_ORBS,
        "max_shell": 2,
    },
    "bcc_fe_spd_s1": {
        "label": "bcc Fe (s,p,d, 18 orb, 1 shell)",
        "bns": (139, 537),
        "lattice": BCC_LATTICE,
        "wyckoff": Wyckoff("a"),
        "orbitals": SPD_ORBS,
        "max_shell": 1,
    },
    "fcc_pt_spt2g_s1": {
        "label": "fcc Pt (s,p,t2g, 14 orb, 96 ops, 1s)",
        "bns": (225, 117),
        "lattice": FCC_LATTICE,
        "wyckoff": Wyckoff("a"),
        "orbitals": SPT2G_ORBS,
        "max_shell": 1,
    },
    "chiral_te_p_s2": {
        "label": "Chiral Te (p, 18 orb, 2 shells)",
        "bns": (152, 34),
        "lattice": HEX_P_LATTICE,
        "wyckoff": Wyckoff("a", position=(Fraction(1, 4), 0, 0)),
        "orbitals": P_ORBS,
        "max_shell": 2,
    },
    "co3sn2s2_d_s1": {
        "label": "Co3Sn2S2 (Co d, 30 orb, 1 shell)",
        "bns": (166, 101),
        "lattice": TRIG_R_LATTICE,
        "wyckoff": Wyckoff("d"),
        "orbitals": D_ORBS,
        "max_shell": 1,
    },
}

DEFAULT_SUITE = list(BENCHMARK_MODELS)


def peak_rss_mb() -> Optional[float]:
    if resource is None:
        return None
    raw = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    # macOS reports bytes; Linux reports kilobytes.
    if platform.system() == "Darwin":
        return raw / (1024.0 * 1024.0)
    return raw / 1024.0


def fmt_rss(value: Optional[float]) -> str:
    return f"{value:8.1f}" if value is not None else f"{'N/A':>8s}"


def run_single(model_key: str) -> Dict[str, Any]:
    spec = BENCHMARK_MODELS[model_key]
    t0 = time.perf_counter()
    pm = mtb.prepare_model(
        lattice=spec["lattice"],
        wyckoffposition=(spec["wyckoff"],),
        symminformation=MSG(bns=spec["bns"]),
        basis_functions=(spec["orbitals"],),
        initial_bond_shells=spec["max_shell"],
    )
    t_prep = time.perf_counter() - t0

    t1 = time.perf_counter()
    hamiltonian = pm.hamiltonian(1)
    for shell in range(2, spec["max_shell"] + 1):
        hamiltonian = hamiltonian + pm.hamiltonian(shell)
    t_ham = time.perf_counter() - t1
    total_wall = time.perf_counter() - t0
    rss_mb = peak_rss_mb()

    canonical_bytes = json.dumps(
        hamiltonian.to_canonical_dict(), sort_keys=True, separators=(",", ":")
    ).encode("utf-8")
    canonical_sha256 = hashlib.sha256(canonical_bytes).hexdigest()

    params = {
        name: Fraction(idx + 1, 10) for idx, name in enumerate(hamiltonian.parameter_names)
    }
    evaluated = hamiltonian.evaluate(params, (Fraction(1, 10), Fraction(1, 5), Fraction(3, 10)))
    eval_flat = [
        [float(val.real), float(val.imag)] for row in evaluated for val in row
    ]

    return {
        "model": model_key,
        "label": spec["label"],
        "shape": list(hamiltonian.shape),
        "max_shell": spec["max_shell"],
        "num_params": len(hamiltonian.parameter_names),
        "parameter_names": list(hamiltonian.parameter_names),
        "covariance_verified": bool(hamiltonian.covariance_verified),
        "prepare_s": round(t_prep, 4),
        "hamiltonian_s": round(t_ham, 4),
        "wall_s": round(total_wall, 4),
        "peak_rss_mb": round(rss_mb, 1) if rss_mb is not None else None,
        "model_identity_sha256": pm.model_identity_sha256,
        "canonical_dict_sha256": canonical_sha256,
        "eval_k_matrix": eval_flat,
    }


def run_in_subprocess(model_key: str) -> Dict[str, Any]:
    proc = subprocess.run(
        [sys.executable, __file__, "--worker", model_key],
        capture_output=True,
        text=True,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"Benchmark worker failed for {model_key} (exit {proc.returncode}):\n{proc.stderr}"
        )
    return json.loads(proc.stdout)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--worker", help=argparse.SUPPRESS)
    parser.add_argument("--models", nargs="+", choices=sorted(BENCHMARK_MODELS), default=DEFAULT_SUITE)
    parser.add_argument("--save", help="Save JSON benchmark results to this path.")
    parser.add_argument("--compare", help="Compare exact parity and timings against a saved JSON.")
    args = parser.parse_args()

    if args.worker:
        print(json.dumps(run_single(args.worker)))
        return 0

    models: List[str] = list(args.models)
    results: Dict[str, Dict[str, Any]] = {}
    for key in models:
        results[key] = run_in_subprocess(key)

    baseline = None
    if args.compare:
        with open(args.compare, encoding="utf-8") as fh:
            baseline = json.load(fh)
    parity_ok = True

    if baseline is None:
        print(f"{'Model':38s} {'Orb':>4s} {'nP':>5s} {'Wall (s)':>9s} {'RSS (MB)':>9s} {'Canonical SHA-256':>18s}")
        print("-" * 89)
        for key in models:
            r = results[key]
            if not r["covariance_verified"]:
                parity_ok = False
            print(
                f"{r['label']:38s} {r['shape'][0]:4d} {r['num_params']:5d} "
                f"{r['wall_s']:9.3f} {fmt_rss(r['peak_rss_mb']):>9s} {r['canonical_dict_sha256'][:16]:>18s}"
            )
    else:
        print(
            f"{'Model':38s} {'Base s':>8s} {'New s':>8s} {'Speedup':>8s} "
            f"{'Base MB':>8s} {'New MB':>8s} {'Parity':>8s}"
        )
        print("-" * 92)
        for key in models:
            r = results[key]
            b = baseline.get(key)
            if b is None:
                parity_ok = False
                print(f"{r['label']:38s} {'(missing in baseline)':>52s}")
                continue
            same_id = r["model_identity_sha256"] == b["model_identity_sha256"]
            same_canon = r["canonical_dict_sha256"] == b["canonical_dict_sha256"]
            same_params = r["parameter_names"] == b["parameter_names"]
            same_len = len(r["eval_k_matrix"]) == len(b["eval_k_matrix"])
            max_diff = (
                max(
                    (
                        abs(a[0] - c[0]) + abs(a[1] - c[1])
                        for a, c in zip(r["eval_k_matrix"], b["eval_k_matrix"])
                    ),
                    default=0.0,
                )
                if same_len
                else float("inf")
            )
            ok = (
                same_id
                and same_canon
                and same_params
                and same_len
                and max_diff <= 1e-12
                and r["covariance_verified"]
            )
            parity_ok = parity_ok and ok
            speedup = b["wall_s"] / r["wall_s"] if r["wall_s"] > 0 else float("inf")
            print(
                f"{r['label']:38s} {b['wall_s']:8.3f} {r['wall_s']:8.3f} {speedup:7.2f}x "
                f"{fmt_rss(b['peak_rss_mb'])} {fmt_rss(r['peak_rss_mb'])} {'EXACT' if ok else 'DIFF!':>8s}"
            )

    if args.save:
        with open(args.save, "w", encoding="utf-8") as fh:
            json.dump(results, fh, indent=2)
        print(f"\nSaved benchmark results to {args.save}")

    return 0 if parity_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
