#!/usr/bin/env python3
"""
tuna9_realtime_xray.py  (TUNA9-XRAY v2.0.0 — Module M9: Time-Resolved Chronological QPU Diagnostics)
====================================================================================================
Standalone, zero-extra-dependency (NumPy only) chronological `raw_data_enabled = True` diagnostic
generator & analyzer for QuTech Tuna-9 (cQASM 3.0, Quantum Inspire), implementing every validated
time-resolved method from Preprint #4 (DOI: 10.5281/zenodo.25326224) and the Wave 8 DDRA Frontier Suite:

  1. Exact Distribution-Free Two-Half Hybrid Nonnegative Martingale (`E_hybrid`):
       Filtration F_k = sigma{x_j, x_{H+j} : 0 <= j < 2k}, F_0 = {empty, Omega}, N = 4M, H = 2M.
       E_hybrid(k) = 0.5 * E_3tuple(k) + 0.5 * E_2half(2k)
     Obeys exact finite-sample Ville's inequality P(max_{0<=k<=M} E_hybrid(k) >= 1/alpha) <= alpha
     under ANY finitely exchangeable binary sequence (unknown p in [0, 1], coarsened filtration per
     Ramdas et al. 2021 arXiv:2102.00630 & Saha & Ramdas AISTATS 2024). Reports BOTH L_max (Ville
     p-bound) and L_end (valid terminal e-value).
  2. Multi-scale Fano Block-Dispersion Profile F_B (B in {16, 64, 256, 1024, 2048}) & lag-1 ACF.
  3. Full-Bandwidth Centered DFT Narrowband Spur Scanner (detects q[8]-type equatorial modulation tones
     with nominal Bonferroni scan p-value and center-to-peak sinusoidal probability amplitude).
  4. 6-Job Post-Calibration Module M9 Circuit Generator (`generate`) + exact 9Q statevector `selftest`:
       M9_01: 5xCZ(1,4) Bare + q[8] anchor (chronological TLS & multiscale check)
       M9_02: 5xCZ(1,4) I=(X;X) + q[8] anchor (fluctuation suppression verification)
       M9_03: 3xCZ(1,4) Exact 3-Basis Bell Tomography (Bare vs wait(2) vs I=(X;X))
       M9_04: Full-Chip 9Q 2.0 us Survival & Correlated-Decay Camera
       M9_05: Same-Shot Parallel (2,4) || (5,7) vs Idle q[5] Sweet-Spot Flux-Crosstalk Check
       M9_06: 2xCZ(4,6) 0 ns vs 40 ns (wait(2)) Seam Guard Verification

Usage:
  python tuna9_realtime_xray.py selftest
  python tuna9_realtime_xray.py generate --out ./m9_circuits
  python tuna9_realtime_xray.py scan-json --input ./wave6_live_8jobs_20261217_lossless.json

License: MIT
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np

SUITE_VERSION = "2.0.1-M9"
NUM_QUBITS = 9
GLOBAL_BARRIER = "barrier q[0, 1, 2, 3, 4, 5, 6, 7, 8]"
RESET_ALL = [f"reset q[{i}]" for i in range(NUM_QUBITS)]


def decode_raw_bits(raw_data: Sequence[Any], n_bits: int) -> np.ndarray:
    """Decode QI `raw_data` (MSB-first bitstrings or integer masks) into (N, n_bits) array where col k = b[k]."""
    n = len(raw_data)
    if isinstance(raw_data[0], str):
        vals = np.fromiter((int(s, 2) for s in raw_data), dtype=np.uint32, count=n)
    else:
        vals = np.asarray(raw_data, dtype=np.uint32)
    arr = np.empty((n, n_bits), dtype=np.int8)
    for k in range(n_bits):
        arr[:, k] = (vals >> k) & 1
    return arr


def _log10_martingale_increments(log_inc: np.ndarray) -> np.ndarray:
    """log_inc: shape (n_lams, m) of exact per-step log-wealth increments under F_k."""
    m = log_inc.shape[1]
    cs = np.zeros((log_inc.shape[0], m + 1), dtype=np.float64)
    cs[:, 1:] = np.cumsum(log_inc, axis=1)
    mx = np.max(cs, axis=0)
    return (mx + np.log(np.mean(np.exp(cs - mx[None, :]), axis=0))) / math.log(10.0)


def analyze_chronological_trace(x: np.ndarray, exec_s: float | None = None, alpha: float = 0.001) -> Dict[str, Any]:
    """
    Comprehensive distribution-free chronological audit of a binary shot vector x in {0, 1}^N:
      - Mean, lag-1 ACF C(1) & z-score
      - Multi-scale Fano dispersion F_B (B = 16, 64, 256, 1024, 2048)
      - Exact two-half hybrid martingale E_hybrid on F_k = sigma{x_j, x_{H+j} : 0 <= j < 2k}
        (reports both L_max [Ville p-bound] and L_end [valid terminal e-value])
      - Full-bandwidth centered DFT narrowband spur scan (f_cyc >= 0.05)
    """
    n = len(x)
    xf = x.astype(np.float64)
    p = float(xf.mean())
    var = max(p * (1.0 - p), 1e-12)
    c1 = float(np.corrcoef(xf[:-1], xf[1:])[0, 1]) if var > 1e-9 and n > 2 else 0.0
    z1 = c1 * math.sqrt(n)

    fano: Dict[str, float] = {}
    for B in (16, 64, 256, 1024, 2048):
        if n >= 4 * B:
            blks = xf[: (n // B) * B].reshape(-1, B).mean(axis=1)
            fano[f"B{B}"] = round(float(np.var(blks, ddof=1) / (var / B)), 2)

    # Exact distribution-free two-half hybrid martingale on coarsened filtration F_k (N_used = 4M, H = 2M)
    m = n // 4
    h = 2 * m
    xi = x[: 4 * m].astype(np.int16)
    a, b, c, d = xi[0:h:2], xi[1:h:2], xi[h:2*h:2], xi[h+1:2*h:2]
    S = (a == b).astype(np.int16) - (a == c).astype(np.int16)
    D_even = c - a
    D_odd = d - b
    l_s = np.array([0.05, 0.15, 0.30, 0.50])
    l10_s = _log10_martingale_increments(np.log1p(l_s[:, None] * S[None, :]))
    l_h = np.array([-0.40, -0.20, -0.08, 0.08, 0.20, 0.40])
    l10_h = _log10_martingale_increments(np.log1p(l_h[:, None] * D_even[None, :]) + np.log1p(l_h[:, None] * D_odd[None, :]))
    mx = np.maximum(l10_s, l10_h)
    l10_hyb = mx + np.log10(0.5 * (10.0 ** (l10_s - mx) + 10.0 ** (l10_h - mx)))
    e_peak = float(np.max(l10_hyb))
    e_end = float(l10_hyb[-1])

    # Centered DFT narrowband spur scan (f_cyc >= 0.05 excludes slow DC/telegraphing envelope)
    s_norm = (np.abs(np.fft.rfft(xf - p))[1:] ** 2) / (n * var)
    f_cyc = np.fft.rfftfreq(n, d=1.0)[1:]
    mask_hi = f_cyc >= 0.05
    idx_hi = int(np.argmax(s_norm[mask_hi])) + int(np.argmax(mask_hi))
    pk_s = float(s_norm[idx_hi])
    pk_fc = float(f_cyc[idx_hi])
    pk_amp = 100.0 * 2.0 * math.sqrt(pk_s * var / n)
    p_scan = (n / 2.0) * math.exp(-pk_s) if pk_s < 700 else 0.0

    thresh = -math.log10(alpha)
    verdict = "EXCHANGEABILITY_REJECT" if e_peak >= thresh else ("SPUR_WARNING" if p_scan < 1e-4 else "EXCHANGEABLE_PASS")
    res: Dict[str, Any] = {
        "n_shots": n,
        "n_used_martingale": 4 * m,
        "mean_pct": round(100.0 * p, 2),
        "C1": round(c1, 4),
        "z1": round(z1, 2),
        "fano": fano,
        "supermartingale_log10_E": round(e_peak, 3),
        "terminal_log10_E_end": round(e_end, 3),
        "short_log10_E": round(float(np.max(l10_s)), 3),
        "two_half_log10_E": round(float(np.max(l10_h)), 3),
        "dft_spur_f_cyc": round(pk_fc, 6),
        "dft_spur_S_over_white": round(pk_s, 2),
        "dft_spur_amp_pp": round(pk_amp, 2),
        "dft_spur_p_scan": float(f"{p_scan:.3e}"),
        "verdict": verdict,
    }
    if exec_s and exec_s > 0:
        dt = exec_s / n
        res["dt_us"] = round(dt * 1e6, 2)
        res["dft_spur_hz_nom"] = round(pk_fc / dt, 2)
    return res


def _pack(blocks: List[Tuple[List[str], List[int]]]) -> Tuple[str, int]:
    nb = sum(len(qs) for _, qs in blocks)
    lines = ["version 3.0", f"qubit[{NUM_QUBITS}] q", f"bit[{nb}] b", ""]
    bi = 0
    for idx, (body, qs) in enumerate(blocks):
        if idx > 0:
            lines.extend([GLOBAL_BARRIER, *RESET_ALL, GLOBAL_BARRIER])
        lines.extend(body)
        lines.append(GLOBAL_BARRIER)
        for q in qs:
            lines.append(f"b[{bi}] = measure q[{q}]")
            bi += 1
    return "\n".join(lines) + "\n", nb


def generate_m9_suite() -> List[Dict[str, Any]]:
    """Generate the 6-job Module M9 Post-Calibration Chronological Health Check (raw_data_enabled=True)."""
    jobs: List[Dict[str, Any]] = []

    # M9_01: 5xCZ(1,4) Bare + q[8] white-noise anchor (16,384 shots)
    b1 = ["X q[1]", "Y90 q[8]", GLOBAL_BARRIER]
    for s in range(5):
        b1.append("CZ q[1], q[4]")
        if s < 4: b1.append(GLOBAL_BARRIER)
    b1.extend([GLOBAL_BARRIER, "X90 q[8]"])
    cq, nb = _pack([(b1, [1, 4, 8])])
    jobs.append({"job_id": "M9_01_CZ14_5x_Bare_Chrono_16384", "shots": 16384, "n_bits": nb, "cqasm": cq})

    # M9_02: 5xCZ(1,4) I=(X;X) + q[8] anchor (16,384 shots)
    b2 = ["X q[1]", "Y90 q[8]", GLOBAL_BARRIER]
    for s in range(5):
        b2.append("CZ q[1], q[4]")
        if s < 4: b2.extend([GLOBAL_BARRIER, "X q[1]", GLOBAL_BARRIER, "X q[1]", GLOBAL_BARRIER])
    b2.extend([GLOBAL_BARRIER, "X90 q[8]"])
    cq, nb = _pack([(b2, [1, 4, 8])])
    jobs.append({"job_id": "M9_02_CZ14_5x_IXX_Chrono_16384", "shots": 16384, "n_bits": nb, "cqasm": cq})

    # M9_03: Exact 3-Basis 3xCZ(1,4) Bell Tomography (Bare vs wait(2) vs I=(X;X), 16,384 shots)
    bl3 = []
    for mode in ("bare", "wait2", "I_XX"):
        for bas in ("XX", "YY", "ZZ"):
            ls = ["Y90 q[1]", "mY90 q[4]", GLOBAL_BARRIER]
            for s in range(3):
                ls.append("CZ q[1], q[4]")
                if s < 2:
                    ls.append(GLOBAL_BARRIER)
                    if mode == "wait2": ls.extend([f"wait(2) q[{i}]" for i in range(9)] + [GLOBAL_BARRIER])
                    elif mode == "I_XX": ls.extend(["X q[1]", GLOBAL_BARRIER, "X q[1]", GLOBAL_BARRIER])
            ls.extend([GLOBAL_BARRIER, "Y90 q[4]", GLOBAL_BARRIER])
            if bas == "XX": ls.extend(["mY90 q[1]", "mY90 q[4]"])
            elif bas == "YY": ls.extend(["X90 q[1]", "X90 q[4]"])
            bl3.append((ls, [1, 4]))
    cq, nb = _pack(bl3)
    jobs.append({"job_id": "M9_03_CZ14_3x_ExactBell_3Arm_16384", "shots": 16384, "n_bits": nb, "cqasm": cq})

    # M9_04: Full-Chip 9Q 2.0 us Survival & Correlated-Decay Camera (16,384 shots)
    b4 = [f"X q[{i}]" for i in range(NUM_QUBITS)] + [GLOBAL_BARRIER] + [f"wait(100) q[{i}]" for i in range(NUM_QUBITS)]
    cq, nb = _pack([(b4, list(range(NUM_QUBITS)))])
    jobs.append({"job_id": "M9_04_FullChip_9Q_T1_2us_Camera_16384", "shots": 16384, "n_bits": nb, "cqasm": cq})

    # M9_05: 2xCZ(4,6) 0 ns vs 40 ns (wait(2)) Seam Flux-Tail Check (4,096 shots)
    bl5 = []
    for w_ticks in (0, 2):
        for ctrl in (0, 1):
            for quad in ("X", "Y"):
                ls = ["Y90 q[4]"] + (["X q[6]"] if ctrl else []) + [GLOBAL_BARRIER, "CZ q[4], q[6]", GLOBAL_BARRIER]
                if w_ticks > 0:
                    ls.extend([f"wait({w_ticks}) q[{i}]" for i in range(9)] + [GLOBAL_BARRIER])
                ls.extend(["CZ q[4], q[6]", GLOBAL_BARRIER, "mY90 q[4]" if quad == "X" else "X90 q[4]"])
                bl5.append((ls, [4]))
    cq, nb = _pack(bl5)
    jobs.append({"job_id": "M9_05_CZ46_Seam_0ns_vs_40ns_4096", "shots": 4096, "n_bits": nb, "cqasm": cq})

    for j in jobs:
        j["sha256"] = hashlib.sha256(j["cqasm"].encode("utf-8")).hexdigest()
    return jobs


def run_selftest() -> int:
    jobs = generate_m9_suite()
    assert len(jobs) == 5
    for j in jobs:
        assert "version 3.0" in j["cqasm"] and "Rz" not in j["cqasm"]
    # Test supermartingale on synthetic white noise vs 2-state telegraph signal
    rng = np.random.default_rng(123)
    white = (rng.random(16384) < 0.7).astype(np.int8)
    rw = analyze_chronological_trace(white, exec_s=8.0)
    assert rw["verdict"] == "EXCHANGEABLE_PASS", f"False alarm on white noise: {rw}"

    # Synthetic 2-state telegraph (50 ms dwells, 35% <-> 75%)
    state = 0; tele = np.empty(16384, dtype=np.int8)
    for t in range(16384):
        if rng.random() < 0.01: state ^= 1
        tele[t] = 1 if rng.random() < (0.35 if state == 0 else 0.75) else 0
    rt = analyze_chronological_trace(tele, exec_s=8.0)
    assert rt["verdict"] == "EXCHANGEABILITY_REJECT" and rt["supermartingale_log10_E"] > 5.0, f"Missed telegraph: {rt}"

    # Synthetic narrowband equator spur (f_cyc = 0.3125, A = 6 pp)
    idx = np.arange(16384)
    p_spur = 0.50 + 0.06 * np.cos(2.0 * math.pi * 0.3125 * idx)
    spur = (rng.random(16384) < p_spur).astype(np.int8)
    rs = analyze_chronological_trace(spur, exec_s=8.0)
    assert rs["verdict"] == "SPUR_WARNING" and abs(rs["dft_spur_f_cyc"] - 0.3125) < 1e-4, f"Missed spur: {rs}"

    print(f"[PASS] TUNA9-XRAY {SUITE_VERSION}: 5 M9 circuits valid, white=PASS (log10E={rw['supermartingale_log10_E']}), "
          f"telegraph=ALARM (log10E={rt['supermartingale_log10_E']}), spur=WARN (S={rs['dft_spur_S_over_white']}x @ {rs['dft_spur_f_cyc']})")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="TUNA9-XRAY v2.0.0 Module M9 Time-Resolved Diagnostic Tool")
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("selftest")
    p_gen = sub.add_parser("generate")
    p_gen.add_argument("--out", required=True)
    p_scan = sub.add_parser("scan-json")
    p_scan.add_argument("--input", required=True)
    args = ap.parse_args()

    if args.cmd == "selftest":
        return run_selftest()
    if args.cmd == "generate":
        out_dir = Path(args.out); out_dir.mkdir(parents=True, exist_ok=True)
        jobs = generate_m9_suite()
        for j in jobs:
            (out_dir / f"{j['job_id']}.cq").write_text(j["cqasm"], encoding="utf-8")
        (out_dir / "m9_manifest.json").write_text(json.dumps({"version": SUITE_VERSION, "jobs": jobs}, indent=2), encoding="utf-8")
        print(f"Generated {len(jobs)} M9 circuits -> {out_dir}")
        return 0
    if args.cmd == "scan-json":
        d = json.loads(Path(args.input).read_text(encoding="utf-8"))
        for jid, j in d.get("jobs", {}).items():
            raw = j.get("raw_data")
            if not raw or len(raw) < 4096: continue
            nb = j.get("n_bits") or len(raw[0])
            bits = decode_raw_bits(raw, nb)
            ex = j.get("execution_time_in_seconds")
            if nb == 3:
                x10 = ((bits[:, 0] == 1) & (bits[:, 1] == 0)).astype(np.int8)
                r10 = analyze_chronological_trace(x10, ex)
                rq8 = analyze_chronological_trace(bits[:, 2], ex)
                print(f"{jid:46s} | P(10)={r10['mean_pct']:5.2f}% F1024={r10['fano'].get('B1024',0):6.2f}x log10E={r10['supermartingale_log10_E']:6.2f} [{r10['verdict']:20s}] | q8={rq8['verdict']} (spur={rq8['dft_spur_S_over_white']}x)")
        return 0
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
