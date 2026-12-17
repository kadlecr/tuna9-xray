#!/usr/bin/env python3
"""
TUNA9-XRAY v2.0.1 — Unified Self-Contained Gate-Level QPU Diagnostic Suite
=========================================================================
Formalizes every informative hardware characterization probe developed across
1,400+ live jobs (>18.8M shots) on QuTech Tuna-9 (Quantum Inspire, cQASM 3.0)
into a single, reproducible, self-contained benchmark & health-check suite
that QuTech (or any user) can generate, run, and analyze autonomously.

v2.0.1 / v1.2 live-validated upgrades (live-verified on physical Tuna-9, cQASM 3.0):
  - M0_02: Bipartite checkerboard SPAM crosstalk + non-palindromic asymmetric bit-order verifier.
  - M5_01: Added all-pairwise shot-level covariances `Cov(S_i, S_j)` + `log R` + bootstrap 95% CI.
  - M5_04a/b/c: First-order signed linear equator 1Q pulse-area ladder (`n ∈ {1,3,9,11,17,19} × X90`,
    paired SPAM-cancelling `arcsin` fit across all 9Q; replaces quadratic unsigned 9×X).
  - M5_05..09: Exact unpooled per-edge native Bell fidelity lower bound `F >= (XX + ZZ)/2` (3 isolated
    pairs in quick; all 12 native edges via 4-edge-coloring in full).
  - M5_10..13: Same-pair complex `(X, Y | b ∈ {0,1})` `4×CZ` conditional-phase (`delta_CZ_deg`) &
    local Stark/flux Z-phase (`phi_local_deg`) demodulator (7 key edges in quick; all 12 in full).
  - Companion modules in this repository: `tuna9_realtime_xray.py` (`v2.0.1-M9`, exact F_k hybrid
    martingale + DFT sentinel) and `tuna9_protected_compiler.py` (`v2.0.0`, parallel CZ serializer,
    CZ(4,6) seam guard, I_XX echo, and Clifford single-X frame generator).

v1.1 live-validated upgrades (after 28/28 live run on Tuna-9, Project 891217, 2026-12-14):
  - Strict Tuna-9 OpenSquirrel grammar: no `//` comments in emitted cQASM, `Rx(pi)/Ry(pi)` in XY8/XX8.
  - Duration-matched Shadow Sentinel M8_02 (1,760 ns in both arms, live-verified +0.073 +/- 0.264 pp, Project 891271).

Modules covered (M0–M8):
  M0: Readout Health, SPAM & Latch Brackets (Start + End) + Bipartite Checkerboard Crosstalk & Bit-Order Tagger
  M1: ISA 3-Axis Orientation Parity (s_X s_Y s_Z = ±1), Cross-Qubit ±60° Phase-Immune `W` Probe & Reset Verification
      (+ optional --include-overlap-regression for Quantify <600 ns measure overlap DEAD-67)
  M2: Effective Temperature (T_eff), Multi-Point T1 & Non-Exponential Intercept + Dirty-Sink Exhaust (N18)
  M3: Chip-Wide Unaliased 2-Time Bipartite Ramsey Detuning, Hahn Echo T2 & Static-ZZ Map
  M4: Plasmon / |2> Leakage Stress Screen (Complement-Pair {I,X} + 1Q/2Q CZ-Train + T1-Matched Control)
      with built-in DEAD-61/73/145/149 firewalls (within-shot AB/BA & explicit r_2=0.5 caveat)
  M5: Reflections I — Mirror RB (+ Pairwise Covariances & Bootstrap CI), Two-Mirror (K_I+K_Z) Bell-Walsh
      Pauli Channel Interferometry, Linear 1Q Pulse-Area Ladder, Unpooled All-12 Bell `F >= (XX+ZZ)/2`,
      and Complex `(X,Y|b)` 4×CZ Conditional-Phase / Stark-Phase Demodulator
  M6: Reflections II — Pulse/Flux Tails, Ringdown & Short-Timescale Memory:
      (a) K=8 Reset-Less Lag-1 Autocorrelation Memory Thermometer (Wave H)
      (b) Coupler Reload & Sub-us Decay Sweep (AK1/AK2: tau = 0, 0.3, 1.0, 3.0 us)
      (c) Within-Shot AB/BA Segment-Order Flux-Tail & 4-Arm Hadamard {I, Z1, Z4, Z1Z4} Separation
      (d) XY8 vs XXbar8 Dynamical Decoupling & Duty-Cycle Reflection Check (Wave O/P)
  M7: Directed MCM Backaction (all 24 edges via 7 zero-collision groups), Occupancy Blockade (X-MCM-X),
      Triple-Bit Co-Measurement Collapse & Staggered Readout (AK4/AN1/AN3), Mid-MCM Hahn Echo Rescue
  M8: System Integration — bit[18] 3x3 Packing + Shadow Sentinel, Mermin-3 Witness,
      Reset-Free Repetition Code (Span-1 vs Span-2 Decoder Parity), and Interleaved Drift Index

Profiles:
  --profile quick   : 36 jobs (~5.4 min Tuna-9 execution time; daily / post-calibration check)
  --profile full    : 72 jobs (~10.8 min Tuna-9 execution time; complete chip X-ray)

Usage:
  python tuna9_xray_suite.py generate --profile quick --out ./xray_quick
  python tuna9_xray_suite.py generate --profile full  --out ./xray_full
  python tuna9_xray_suite.py selftest                 # Runs syntax, topology, firewall & exact statevector checks
  python tuna9_xray_suite.py analyze  --manifest ./xray_quick/manifest.json --results ./results.json
  python tuna9_xray_suite.py run-qi   --manifest ./xray_quick/manifest.json --backend Tuna-9 --shots 16384

Zero external dependencies required for generate / analyze / selftest (optional: numpy for full statevector
check in selftest; optional: quantuminspire SDK only when invoking run-qi).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import sys
from dataclasses import dataclass, field, asdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

# =============================================================================
# 1. Tuna-9 Hardware Topology & Hard Firewalls (DEAD-60..168)
# =============================================================================

NUM_QUBITS = 9
MAX_CLASSICAL_BITS = 18  # Verified live on Tuna-9 (Wave M/N/AM)
TICK_NS = 20             # 1 wait() tick = 20 ns on Tuna-9
RINGDOWN_TICKS = 30      # 600 ns minimum safe gap between repeated measure on same qubit (DEAD-67)
GLOBAL_BARRIER = "barrier q[0, 1, 2, 3, 4, 5, 6, 7, 8]"

NATIVE_EDGES: Tuple[Tuple[int, int], ...] = (
    (0, 1), (0, 2), (1, 3), (1, 4), (2, 4), (2, 5),
    (3, 6), (4, 6), (4, 7), (5, 7), (6, 8), (7, 8),
)
NATIVE_EDGE_SET: Set[Tuple[int, int]] = set(NATIVE_EDGES)

# Exact 4-edge-coloring (König decomposition) of the 12 native edges — zero vertex collisions per layer
EDGE_MATCHINGS: Tuple[Tuple[Tuple[int, int], ...], ...] = (
    ((0, 1), (2, 4), (3, 6), (5, 7)),
    ((0, 2), (1, 4), (6, 8)),
    ((1, 3), (2, 5), (4, 7)),
    ((4, 6), (7, 8)),
)

# Bipartition of the 3x3 Tuna-9 graph (zero adjacent pairs within each color)
BIPARTITE_A: Tuple[int, ...] = (0, 3, 4, 5, 8)
BIPARTITE_B: Tuple[int, ...] = (1, 2, 6, 7)

# Distance-3 independent MCM measurement groups covering ALL 24 directed neighbor edges with ZERO spectator collision
MCM_GROUPS: Tuple[Tuple[str, Tuple[int, ...], Tuple[int, ...]], ...] = (
    ("G1_m0_m8", (0, 8), (1, 2, 6, 7)),
    ("G2_m3_m5", (3, 5), (1, 6, 2, 7)),
    ("G3_m1",    (1,),   (0, 3, 4)),
    ("G4_m2",    (2,),   (0, 4, 5)),
    ("G5_m6",    (6,),   (3, 4, 8)),
    ("G6_m7",    (7,),   (4, 5, 8)),
    ("G7_m4",    (4,),   (1, 2, 6, 7)),
)

# Three mutually isolated native pairs (avoiding q[2] Class-I sink and q[3] short-T1 sink)
ISOLATED_PAIRS: Tuple[Tuple[int, int], ...] = ((0, 1), (4, 6), (5, 7))
# Healthy 5Q snake avoiding q[0] (latch risk), q[3] (short T1), and q[7] (DEAD-135)
HEALTHY_5Q_SNAKE: Tuple[int, int, int, int, int] = (5, 2, 4, 6, 8)  # D0=5, A0=2, D1=4, A1=6, D2=8

# Nominal qubit frequencies (GHz) used solely to convert equilibrium P(|1>) into T_eff (mK);
# QuTech can override via --freq-ghz-json with exact current calibration table.
DEFAULT_FREQ_GHZ = 5.0


def snap_5deg(radians: float) -> float:
    """Quantize rotation angle onto Tuna-9's 5-degree grid (QP0322)."""
    deg = round(math.degrees(radians) / 5.0) * 5.0
    deg = ((deg + 180.0) % 360.0) - 180.0
    return math.radians(deg)


def fmt_rad(radians: float) -> str:
    return f"{snap_5deg(radians):.8f}"


def wait_all(ticks: int, qubits: Sequence[int] = tuple(range(NUM_QUBITS))) -> List[str]:
    if ticks <= 0:
        return []
    return [f"wait({ticks}) q[{q}]" for q in qubits]


def synth_rz(qubit: int, deg: float) -> List[str]:
    """Zero-Rz synthesis immune to DEAD-60/DEAD-97 orientation parity: mX90; Ry(theta); X90."""
    rad = snap_5deg(math.radians(deg))
    if abs(rad) < 1e-12:
        return []
    return [
        f"mX90 q[{qubit}]",
        GLOBAL_BARRIER,
        f"Ry({rad:.8f}) q[{qubit}]",
        GLOBAL_BARRIER,
        f"X90 q[{qubit}]",
        GLOBAL_BARRIER,
    ]


def build_cqasm(n_bits: int, body: Sequence[str], header_comment: str = "") -> str:
    assert 1 <= n_bits <= MAX_CLASSICAL_BITS, f"n_bits={n_bits} exceeds bit[{MAX_CLASSICAL_BITS}]"
    # v1.1 strict Tuna-9 OpenSquirrel grammar: emit clean cQASM 3.0 starting directly on `version 3.0` (no `//` comments)
    _ = header_comment
    lines: List[str] = [
        "version 3.0",
        f"qubit[{NUM_QUBITS}] q",
        f"bit[{n_bits}] b",
        "",
    ]
    lines.extend(body)
    return "\n".join(lines).rstrip() + "\n"


def wrap_within_shot_ab(
    body_a: Sequence[str],
    body_b: Sequence[str],
    meas_qubits: Sequence[int],
    reset_qubits: Sequence[int] = tuple(range(NUM_QUBITS)),
    comment: str = "",
) -> str:
    """
    DDRA-FRONTIER-INV-1: Within-shot `A -> meas -> reset -> B -> meas` interleaver.
    Eliminates multi-minute calibration/TLS drift (DEAD-61, DEAD-161) to first order;
    paired with B->reset->A partner to expose & cancel segment-order flux tails (DEAD-165).
    Bit layout: b[0..k-1] = first arm, b[k..2k-1] = second arm.
    """
    k = len(meas_qubits)
    assert 2 * k <= MAX_CLASSICAL_BITS, f"2*{k} exceeds bit[{MAX_CLASSICAL_BITS}]"
    lines: List[str] = []
    lines.extend(body_a)
    lines.append(GLOBAL_BARRIER)
    for i, q in enumerate(meas_qubits):
        lines.append(f"b[{i}] = measure q[{q}]")
    lines.append(GLOBAL_BARRIER)
    for q in reset_qubits:
        lines.append(f"reset q[{q}]")
    lines.append(GLOBAL_BARRIER)
    lines.extend(body_b)
    lines.append(GLOBAL_BARRIER)
    for i, q in enumerate(meas_qubits):
        lines.append(f"b[{k + i}] = measure q[{q}]")
    return build_cqasm(2 * k, lines, comment)


@dataclass
class DiagnosticJob:
    job_id: str
    module: str
    title: str
    profile: str  # "quick" (included in both quick & full) or "full" (full only)
    allow_rz: bool
    cqasm: str
    n_bits: int
    meta: Dict[str, Any] = field(default_factory=dict)
    sha256: str = ""

    def finalize(self) -> "DiagnosticJob":
        self.sha256 = hashlib.sha256(self.cqasm.encode("utf-8")).hexdigest()
        return self


# =============================================================================
# 2. Circuit Generators for Modules M0 through M8
# =============================================================================

def gen_m0_brackets(tag: str, profile: str = "quick") -> List[DiagnosticJob]:
    """M0: Start/End all-0 & all-1 SPAM + Latch brackets (within-shot |0..0> -> reset -> |1..1>)."""
    # Packed into 1 job using bit[18]: b[0..8] = all-0 baseline, b[9..17] = all-1 baseline!
    body_a = [GLOBAL_BARRIER]
    body_b = [f"X q[{i}]" for i in range(NUM_QUBITS)]
    cq = wrap_within_shot_ab(
        body_a, body_b, list(range(NUM_QUBITS)),
        comment=f"M0 {tag} bracket: b[0..8]=|0^9> (thermal/e01/latch-1), b[9..17]=|1^9> (e10/latch-0)"
    )
    jobs = [DiagnosticJob(
        job_id=f"M0_{tag}_spam_latch_bracket",
        module="M0",
        title=f"All-9 SPAM & RO-Latch Bracket ({tag})",
        profile=profile,
        allow_rz=False,
        cqasm=cq,
        n_bits=18,
        meta={"tag": tag, "qubits": list(range(NUM_QUBITS)), "layout": "b0..8=|0>, b9..17=|1>"},
    ).finalize()]

    if tag == "START":
        # M0_02 (v1.2, ported from FORTE-XRAY FM0): Bipartite checkerboard SPAM crosstalk + asymmetric bit-order tagger
        # Arm A (b[0..8]): BIPARTITE_A (0,3,4,5,8)=|1>, BIPARTITE_B (1,2,6,7)=|0> -> every qubit opposite its neighbors!
        # Arm B (b[9..17]): non-palindromic tagger q[0,1,4,8]=|1> -> uniquely verifies every individual bit index (MSB).
        chk_a = [f"X q[{q}]" for q in BIPARTITE_A]
        tag_ones = (0, 1, 4, 8)
        tag_b = [f"X q[{q}]" for q in tag_ones]
        jobs.append(DiagnosticJob(
            job_id="M0_02_checkerboard_bitorder_crosstalk",
            module="M0",
            title="Bipartite Checkerboard SPAM Crosstalk & Asymmetric Bit-Order Verifier",
            profile="quick",
            allow_rz=False,
            cqasm=wrap_within_shot_ab(
                chk_a, tag_b, list(range(NUM_QUBITS)),
                comment="M0_02: Arm A=bipartite checkerboard (SetA=1,SetB=0), Arm B=asymmetric bit-order tagger q[0,1,4,8]=1",
            ),
            n_bits=18,
            meta={"probe": "checkerboard_bitorder", "checkerboard_ones": list(BIPARTITE_A), "tag_ones": list(tag_ones)},
        ).finalize())
    return jobs


def gen_m1_isa_parity_and_reset(include_overlap_regression: bool = False) -> List[DiagnosticJob]:
    """M1: 0-CZ 3-axis orientation parity (s_X s_Y s_Z = ±1) + within-shot reset canary (+ optional DEAD-67)."""
    jobs: List[DiagnosticJob] = []

    # M1_01: All-9 parameterized parity: Rx(+pi/2); Rz(+pi/2); Ry(-pi/2) -> reset -> Rz(-pi/2)
    # Right-handed (+1): arm A -> |0>, arm B -> |1>. Left-handed (-1, Tuna-9): arm A -> |1>, arm B -> |0>.
    p90 = fmt_rad(math.pi / 2)
    m90 = fmt_rad(-math.pi / 2)
    arm_a = [f"Rx({p90}) q[{i}]" for i in range(NUM_QUBITS)] + [GLOBAL_BARRIER] + \
            [f"Rz({p90}) q[{i}]" for i in range(NUM_QUBITS)] + [GLOBAL_BARRIER] + \
            [f"Ry({m90}) q[{i}]" for i in range(NUM_QUBITS)]
    arm_b = [f"Rx({p90}) q[{i}]" for i in range(NUM_QUBITS)] + [GLOBAL_BARRIER] + \
            [f"Rz({m90}) q[{i}]" for i in range(NUM_QUBITS)] + [GLOBAL_BARRIER] + \
            [f"Ry({m90}) q[{i}]" for i in range(NUM_QUBITS)]
    jobs.append(DiagnosticJob(
        job_id="M1_01_parity_param_all9",
        module="M1",
        title="0-CZ 3-Axis Orientation Parity (Parameterized Rx/Rz/Ry, all 9Q)",
        profile="quick",
        allow_rz=True,
        cqasm=wrap_within_shot_ab(arm_a, arm_b, list(range(NUM_QUBITS)),
                                  comment="M1_01: Arm A=Rx(+90);Rz(+90);Ry(-90) [RH->0, LH->1], Arm B=Rz(-90) [RH->1, LH->0]"),
        n_bits=18,
        meta={"probe": "parity_param", "rh_expected": {"A": 0, "B": 1}, "lh_expected": {"A": 1, "B": 0}},
    ).finalize())

    # M1_02: Named Clifford parity (X90; S; mY90 vs X90; Sdag; mY90) — full profile
    na = [f"X90 q[{i}]" for i in range(NUM_QUBITS)] + [GLOBAL_BARRIER] + \
         [f"S q[{i}]" for i in range(NUM_QUBITS)] + [GLOBAL_BARRIER] + \
         [f"mY90 q[{i}]" for i in range(NUM_QUBITS)]
    nb = [f"X90 q[{i}]" for i in range(NUM_QUBITS)] + [GLOBAL_BARRIER] + \
         [f"Sdag q[{i}]" for i in range(NUM_QUBITS)] + [GLOBAL_BARRIER] + \
         [f"mY90 q[{i}]" for i in range(NUM_QUBITS)]
    jobs.append(DiagnosticJob(
        job_id="M1_02_parity_named_clifford_all9",
        module="M1",
        title="0-CZ 3-Axis Orientation Parity (Named X90/S/Sdag/mY90, all 9Q)",
        profile="full",
        allow_rz=True,
        cqasm=wrap_within_shot_ab(na, nb, list(range(NUM_QUBITS)),
                                  comment="M1_02: Named Clifford parity check across all 9Q"),
        n_bits=18,
        meta={"probe": "parity_named", "rh_expected": {"A": 0, "B": 1}, "lh_expected": {"A": 1, "B": 0}},
    ).finalize())

    # M1_03: Within-shot reset efficacy & spectator survival check (all 9Q reset)
    # b[0..8] = |1^9> pre-reset, then reset q[0..8], then b[9..17] = residual |1> after reset.
    reset_a = [f"X q[{i}]" for i in range(NUM_QUBITS)]
    reset_b = [GLOBAL_BARRIER]
    jobs.append(DiagnosticJob(
        job_id="M1_03_within_shot_reset_all9",
        module="M1",
        title="Within-Shot Passive Reset Efficacy (all 9Q)",
        profile="quick",
        allow_rz=False,
        cqasm=wrap_within_shot_ab(reset_a, reset_b, list(range(NUM_QUBITS)),
                                  comment="M1_03: b[0..8]=|1^9> before reset, b[9..17]=residual excitation after reset"),
        n_bits=18,
        meta={"probe": "within_shot_reset"},
    ).finalize())

    # Optional DEAD-67 regression test (ONLY if explicitly requested; expected to fail unless compiler fixes overlap)
    if include_overlap_regression:
        body = [
            "X q[4]",
            GLOBAL_BARRIER,
            "b[0] = measure q[2]",
            GLOBAL_BARRIER,
            "b[1] = measure q[2]",
            GLOBAL_BARRIER,
            "b[2] = measure q[4]",
        ]
        jobs.append(DiagnosticJob(
            job_id="M1_99_DEAD67_overlap_regression",
            module="M1",
            title="DEAD-67 Quantify Back-to-Back Measure Overlap Regression (expects compile/exec guard)",
            profile="full",
            allow_rz=False,
            cqasm=build_cqasm(3, body, "M1_99: Intentional 0-gap repeated measure q[2] to verify DEAD-67 compiler guard"),
            n_bits=3,
            meta={"probe": "dead67_regression", "intentional_overlap": True},
        ).finalize())

    return jobs


def gen_m2_temperature_t1_and_cooler() -> List[DiagnosticJob]:
    """M2: Effective temperature (P_eq), multi-point T1 + non-exponential intercept check, and q[3] dirty-sink cooler."""
    jobs: List[DiagnosticJob] = []

    # M2_01 (quick): All-9 T1 at 1.0 us (50 ticks) -> reset -> 4.0 us (200 ticks)
    # Combined with M0 (t=0) gives 3-point T1 & non-exponential intercept check (DEAD-166) across all 9Q in 1 job!
    t1_1us = [f"X q[{i}]" for i in range(NUM_QUBITS)] + [GLOBAL_BARRIER] + wait_all(50)
    t1_4us = [f"X q[{i}]" for i in range(NUM_QUBITS)] + [GLOBAL_BARRIER] + wait_all(200)
    jobs.append(DiagnosticJob(
        job_id="M2_01_T1_1us_4us_all9",
        module="M2",
        title="All-9 Multi-Point T1 & Non-Exponential Intercept (1.0 us vs 4.0 us)",
        profile="quick",
        allow_rz=False,
        cqasm=wrap_within_shot_ab(t1_1us, t1_4us, list(range(NUM_QUBITS)),
                                  comment="M2_01: All-9 T1 at 1.0 us (b0..8) and 4.0 us (b9..17) for exp fit & intercept check"),
        n_bits=18,
        meta={"probe": "t1_multipoint", "tA_us": 1.0, "tB_us": 4.0},
    ).finalize())

    # M2_02 (full): Intermediate T1 at 2.0 us (100 ticks) vs 8.0 us (400 ticks) + spectator isolation check
    t1_2us = [f"X q[{i}]" for i in range(NUM_QUBITS)] + [GLOBAL_BARRIER] + wait_all(100)
    t1_8us = [f"X q[{i}]" for i in range(NUM_QUBITS)] + [GLOBAL_BARRIER] + wait_all(400)
    jobs.append(DiagnosticJob(
        job_id="M2_02_T1_2us_8us_all9",
        module="M2",
        title="All-9 Extended T1 Tail (2.0 us vs 8.0 us)",
        profile="full",
        allow_rz=False,
        cqasm=wrap_within_shot_ab(t1_2us, t1_8us, list(range(NUM_QUBITS)),
                                  comment="M2_02: Extended T1 points at 2.0 us and 8.0 us"),
        n_bits=18,
        meta={"probe": "t1_multipoint_ext", "tA_us": 2.0, "tB_us": 8.0},
    ).finalize())

    # M2_03 (quick): Isolated vs all-9 thermal/excitation check on bipartite subsets (detects collective heating)
    iso_a = [f"X q[{i}]" for i in BIPARTITE_A] + [GLOBAL_BARRIER] + wait_all(250)  # 5.0 us
    iso_b = [f"X q[{i}]" for i in BIPARTITE_B] + [GLOBAL_BARRIER] + wait_all(250)  # 5.0 us
    jobs.append(DiagnosticJob(
        job_id="M2_03_isolated_bipartite_T1_5us",
        module="M2",
        title="Isolated Bipartite T1 & Collective-Excitation Heating Check (5.0 us)",
        profile="quick",
        allow_rz=False,
        cqasm=wrap_within_shot_ab(iso_a, iso_b, list(range(NUM_QUBITS)),
                                  comment="M2_03: Excites only A={0,3,4,5,8} vs only B={1,2,6,7} for 5 us; idle qubits measure thermal crosstalk"),
        n_bits=18,
        meta={"probe": "bipartite_t1_thermal", "t_us": 5.0, "setA": list(BIPARTITE_A), "setB": list(BIPARTITE_B)},
    ).finalize())

    # M2_04 (full): N18 Dirty-Qubit Fast Cooler (q[3] sink for q[1] data while q[4] spectator stays alive)
    # vs passive reset destruction of q[4] spectator!
    # Native 3-CZ SWAP(q[1], q[3]) using Ry(±90) (0 Rz): CNOT(1->3) CNOT(3->1) CNOT(1->3)
    def native_swap(a: int, b: int) -> List[str]:
        p90, m90 = fmt_rad(math.pi / 2), fmt_rad(-math.pi / 2)
        return [
            f"Ry({p90}) q[{b}]", GLOBAL_BARRIER, f"CZ q[{a}], q[{b}]", GLOBAL_BARRIER, f"Ry({m90}) q[{b}]", GLOBAL_BARRIER,
            f"Ry({p90}) q[{a}]", GLOBAL_BARRIER, f"CZ q[{a}], q[{b}]", GLOBAL_BARRIER, f"Ry({m90}) q[{a}]", GLOBAL_BARRIER,
            f"Ry({p90}) q[{b}]", GLOBAL_BARRIER, f"CZ q[{a}], q[{b}]", GLOBAL_BARRIER, f"Ry({m90}) q[{b}]", GLOBAL_BARRIER,
        ]

    # Arm A: 2-cycle cooling of hot q[1] via dirty q[3] (wait 3 us between dumps), spectator q[4]=|1>
    cool_a = ["X q[1]", "X q[4]", GLOBAL_BARRIER] + native_swap(1, 3) + wait_all(150) + \
             [GLOBAL_BARRIER, "X q[1]", GLOBAL_BARRIER] + native_swap(1, 3) + wait_all(150)
    # Arm B: Passive reset of q[1] while spectator q[4]=|1> (measures global passive-reset damage to spectator!)
    cool_b = ["X q[1]", "X q[4]", GLOBAL_BARRIER, "reset q[1]", GLOBAL_BARRIER]
    jobs.append(DiagnosticJob(
        job_id="M2_04_N18_dirty_cooler_vs_passive_reset",
        module="M2",
        title="N18 2-Cycle Dirty-Sink Cooler (q[3]) vs Passive Reset Spectator Impact (q[4])",
        profile="full",
        allow_rz=False,
        cqasm=wrap_within_shot_ab(cool_a, cool_b, [1, 3, 4],
                                  comment="M2_04: Arm A=2-cycle q[1]->q[3] fast exhaust (3 us), Arm B=reset q[1] impact on spectator q[4]"),
        n_bits=6,
        meta={"probe": "n18_dirty_cooler", "meas_qubits": [1, 3, 4]},
    ).finalize())

    return jobs


def gen_m3_ramsey_echo_zz() -> List[DiagnosticJob]:
    """M3: Unaliased 2-time bipartite Ramsey (320 ns & 640 ns), Hahn echo, and static-ZZ map."""
    jobs: List[DiagnosticJob] = []
    p90, m90 = fmt_rad(math.pi / 2), fmt_rad(-math.pi / 2)

    def ramsey_block(qubits: Sequence[int], ticks: int, basis: str, echo: bool = False,
                     flip_neighbors: Sequence[int] = ()) -> List[str]:
        lines: List[str] = []
        for fn in flip_neighbors:
            lines.append(f"X q[{fn}]")
        for q in qubits:
            lines.append(f"Ry({p90}) q[{q}]")
        lines.append(GLOBAL_BARRIER)
        if echo:
            half = ticks // 2
            lines.extend(wait_all(half))
            lines.append(GLOBAL_BARRIER)
            for q in qubits:
                lines.append(f"X q[{q}]")
            lines.append(GLOBAL_BARRIER)
            lines.extend(wait_all(ticks - half))
        else:
            lines.extend(wait_all(ticks))
        lines.append(GLOBAL_BARRIER)
        for q in qubits:
            if basis == "X":
                lines.append(f"Ry({m90}) q[{q}]")
            else:
                lines.append(f"Rx({p90}) q[{q}]")
        return lines

    # Quick: 320 ns (16 ticks) X & Y quadrature for Set A and Set B (2 jobs cover all 9Q without ZZ collision!)
    for label, qset in (("SetA", BIPARTITE_A), ("SetB", BIPARTITE_B)):
        rx_320 = ramsey_block(qset, 16, "X")
        ry_320 = ramsey_block(qset, 16, "Y")
        jobs.append(DiagnosticJob(
            job_id=f"M3_01_ramsey320ns_{label}_XY",
            module="M3",
            title=f"Bipartite 320 ns Ramsey X/Y Quadrature ({label}: {list(qset)})",
            profile="quick",
            allow_rz=False,
            cqasm=wrap_within_shot_ab(rx_320, ry_320, list(qset),
                                      comment=f"M3: 320 ns Ramsey X (arm A) and Y (arm B) on non-adjacent {list(qset)}"),
            n_bits=2 * len(qset),
            meta={"probe": "ramsey", "t_ns": 320, "qubits": list(qset), "arms": ("X", "Y")},
        ).finalize())

        # Unaliasing second time point: 640 ns (32 ticks) X & Y — resolves mod 1.56 MHz aliasing (DEAD-139)!
        rx_640 = ramsey_block(qset, 32, "X")
        ry_640 = ramsey_block(qset, 32, "Y")
        jobs.append(DiagnosticJob(
            job_id=f"M3_02_ramsey640ns_{label}_XY",
            module="M3",
            title=f"Bipartite 640 ns Unaliasing Ramsey X/Y ({label}: {list(qset)})",
            profile="quick",
            allow_rz=False,
            cqasm=wrap_within_shot_ab(rx_640, ry_640, list(qset),
                                      comment=f"M3: 640 ns Ramsey X (arm A) and Y (arm B) to unalias Δf on {list(qset)}"),
            n_bits=2 * len(qset),
            meta={"probe": "ramsey_unalias", "t_ns": 640, "qubits": list(qset), "arms": ("X", "Y")},
        ).finalize())

    # Full: Hahn Echo 1.6 us (80 ticks) + Static-ZZ check (Set B in |0> vs |1> while probing Set A!)
    echo_a = ramsey_block(BIPARTITE_A, 80, "X", echo=True)
    echo_b = ramsey_block(BIPARTITE_B, 80, "X", echo=True)
    jobs.append(DiagnosticJob(
        job_id="M3_03_hahn_echo_1p6us_all9",
        module="M3",
        title="All-9 Bipartite Hahn Echo (1.6 us, Set A vs Set B)",
        profile="full",
        allow_rz=False,
        cqasm=wrap_within_shot_ab(echo_a, echo_b, list(range(NUM_QUBITS)),
                                  comment="M3_03: 1.6 us Hahn echo on Set A (arm A) and Set B (arm B)"),
        n_bits=18,
        meta={"probe": "hahn_echo", "t_ns": 1600, "setA": list(BIPARTITE_A), "setB": list(BIPARTITE_B)},
    ).finalize())

    # Static ZZ check: Set A Ramsey 640 ns with Set B=|0> (arm A) vs Set B=|1> (arm B)
    zz_0 = ramsey_block(BIPARTITE_A, 32, "Y", flip_neighbors=())
    zz_1 = ramsey_block(BIPARTITE_A, 32, "Y", flip_neighbors=BIPARTITE_B)
    jobs.append(DiagnosticJob(
        job_id="M3_04_static_ZZ_setA_vs_setB1",
        module="M3",
        title="Chip-Wide Static-ZZ Shift on Set A (Neighbors Set B in |0> vs |1>)",
        profile="full",
        allow_rz=False,
        cqasm=wrap_within_shot_ab(zz_0, zz_1, list(BIPARTITE_A),
                                  comment="M3_04: Y-quadrature shift of Set A at 640 ns with all neighbors in |0> vs |1>"),
        n_bits=2 * len(BIPARTITE_A),
        meta={"probe": "static_zz", "t_ns": 640, "qubits": list(BIPARTITE_A), "flipped": list(BIPARTITE_B)},
    ).finalize())

    return jobs


def gen_m4_plasmon_leakage_screen() -> List[DiagnosticJob]:
    """
    M4: Plasmon / |2> Leakage Stress Screen (N10 + Wave AD/AF/AG upgraded with DEAD-61/73/145/149 firewalls).
    Uses within-shot complement-pair {I, X} delta_IX = P(1|I) + P(1|X) - 1 paired against duration-matched T1 idle!
    """
    jobs: List[DiagnosticJob] = []

    # M4_01 (quick): 1Q Plasmon / DRAG stress (16x X90-mX90 = 32 pulses = 640 ns) on all 9Q:
    # Arm A = stress + I, Arm B = stress + X -> within-shot delta_IX across all 9 qubits!
    def stress_1q(final_x: bool) -> List[str]:
        lines = [f"X q[{i}]" for i in range(NUM_QUBITS)] + [GLOBAL_BARRIER]
        for _ in range(16):
            for i in range(NUM_QUBITS):
                lines.append(f"X90 q[{i}]")
            lines.append(GLOBAL_BARRIER)
            for i in range(NUM_QUBITS):
                lines.append(f"mX90 q[{i}]")
            lines.append(GLOBAL_BARRIER)
        if final_x:
            lines.extend([f"X q[{i}]" for i in range(NUM_QUBITS)])
        return lines

    jobs.append(DiagnosticJob(
        job_id="M4_01_plasmon_1Q_DRAG_stress_deltaIX_all9",
        module="M4",
        title="1Q Plasmon/DRAG Leakage Stress (32x X90/mX90, within-shot {I,X} delta_IX, all 9Q)",
        profile="quick",
        allow_rz=False,
        cqasm=wrap_within_shot_ab(stress_1q(False), stress_1q(True), list(range(NUM_QUBITS)),
                                  comment="M4_01: 1Q plasmon stress |1> -> 16*(X90;mX90) -> {I vs X}; delta_IX = P(1|I)+P(1|X)-1"),
        n_bits=18,
        meta={"probe": "plasmon_1q_deltaIX", "n_pulses": 32, "duration_ns": 640, "caveat": "DEAD-73/145"},
    ).finalize())

    # M4_02 (quick): Duration-matched 640 ns idle complement-pair {I, X} control (eliminates T1 false positive DEAD-61!)
    idle_i = [f"X q[{i}]" for i in range(NUM_QUBITS)] + [GLOBAL_BARRIER] + wait_all(32)
    idle_x = [f"X q[{i}]" for i in range(NUM_QUBITS)] + [GLOBAL_BARRIER] + wait_all(32) + \
             [GLOBAL_BARRIER] + [f"X q[{i}]" for i in range(NUM_QUBITS)]
    jobs.append(DiagnosticJob(
        job_id="M4_02_plasmon_idle640ns_control_deltaIX_all9",
        module="M4",
        title="Duration-Matched 640 ns T1 Idle Complement-Pair Control (all 9Q)",
        profile="quick",
        allow_rz=False,
        cqasm=wrap_within_shot_ab(idle_i, idle_x, list(range(NUM_QUBITS)),
                                  comment="M4_02: Time-matched 640 ns bare idle {I vs X} baseline for M4_01 & M4_03..06"),
        n_bits=18,
        meta={"probe": "plasmon_idle_ctrl", "duration_ns": 640},
    ).finalize())

    # M4_03..06: All 12 native edges tested in 4 parallel König matchings (10x CZ = 600 ns, |10> state-selective!)
    # Each matching runs within-shot: Arm A = 10xCZ + I, Arm B = 10xCZ + X (measuring both endpoints!).
    for m_idx, edges in enumerate(EDGE_MATCHINGS, start=1):
        # Put first endpoint (u) in |1>, second (v) in |0> -> tests |10> loss (like CZ(1,4)!) & delta_IX
        meas_q = [q for e in edges for q in e]
        def cz_stress_arm(final_x: bool, state_mode: str = "10") -> List[str]:
            lines: List[str] = []
            for u, v in edges:
                if state_mode in ("10", "11"):
                    lines.append(f"X q[{u}]")
                if state_mode in ("01", "11"):
                    lines.append(f"X q[{v}]")
            lines.append(GLOBAL_BARRIER)
            for _ in range(10):
                for u, v in edges:
                    lines.append(f"CZ q[{u}], q[{v}]")
                lines.append(GLOBAL_BARRIER)
            if final_x:
                for q in meas_q:
                    lines.append(f"X q[{q}]")
            return lines

        # Matching 2 contains (1,4) and Matching 1 contains (0,1),(2,4) -> include M1 & M2 in quick, M3 & M4 in full
        prof = "quick" if m_idx in (1, 2) else "full"
        jobs.append(DiagnosticJob(
            job_id=f"M4_0{2 + m_idx}_plasmon_10CZ_matching{m_idx}_10_deltaIX",
            module="M4",
            title=f"2Q Coupler/Plasmon 10xCZ Stress Matching {m_idx} ({list(edges)}, |10> delta_IX)",
            profile=prof,
            allow_rz=False,
            cqasm=wrap_within_shot_ab(cz_stress_arm(False, "10"), cz_stress_arm(True, "10"), meas_q,
                                      comment=f"M4: 10xCZ(600ns) on edges {list(edges)} in |10>, Arm A=I, Arm B=X"),
            n_bits=2 * len(meas_q),
            meta={"probe": "plasmon_2q_10cz", "matching": m_idx, "edges": [list(e) for e in edges],
                  "state": "10", "meas_qubits": meas_q, "caveat": "DEAD-73/145"},
        ).finalize())

        # Full profile also checks |11> (standard |11><->|02> leakage channel) on all 4 matchings!
        jobs.append(DiagnosticJob(
            job_id=f"M4_1{m_idx}_plasmon_10CZ_matching{m_idx}_11_deltaIX",
            module="M4",
            title=f"2Q Standard |11><->|02> 10xCZ Stress Matching {m_idx} ({list(edges)}, |11> delta_IX)",
            profile="full",
            allow_rz=False,
            cqasm=wrap_within_shot_ab(cz_stress_arm(False, "11"), cz_stress_arm(True, "11"), meas_q,
                                      comment=f"M4: 10xCZ(600ns) on edges {list(edges)} in |11> (probes |11><->|02>)"),
            n_bits=2 * len(meas_q),
            meta={"probe": "plasmon_2q_10cz_11", "matching": m_idx, "edges": [list(e) for e in edges],
                  "state": "11", "meas_qubits": meas_q, "caveat": "DEAD-73/145"},
        ).finalize())

    # M4_20 (full): AF1/AG2 Non-monotonic N-sweep & spacing check on primary coupler (1,4):
    # Arm A = 1xCZ + wait(27) [600 ns], Arm B = 2xCZ + wait(24) [600 ns] -> tests D2 > D1 nonlinearity!
    ns_a = ["X q[1]", GLOBAL_BARRIER, "CZ q[1], q[4]", GLOBAL_BARRIER] + wait_all(27)
    ns_b = ["X q[1]", GLOBAL_BARRIER, "CZ q[1], q[4]", GLOBAL_BARRIER, "CZ q[1], q[4]", GLOBAL_BARRIER] + wait_all(24)
    jobs.append(DiagnosticJob(
        job_id="M4_20_CZ14_N1_vs_N2_fixed600ns",
        module="M4",
        title="CZ(1,4) Non-Monotonic Step-2 Check (1xCZ vs 2xCZ at fixed 600 ns, |10>)",
        profile="full",
        allow_rz=False,
        cqasm=wrap_within_shot_ab(ns_a, ns_b, [1, 4],
                                  comment="M4_20: Fixed-600ns 1xCZ vs 2xCZ on (1,4) |10> to detect D2>D1 coherent/non-Markovian step"),
        n_bits=4,
        meta={"probe": "cz14_n1_n2", "meas_qubits": [1, 4]},
    ).finalize())

    return jobs


def gen_m5_reflections_mirrors_and_bb1() -> List[DiagnosticJob]:
    """
    M5: Reflections I — Mirror RB (serial vs 6Q parallel crosstalk), Two-Mirror (K_I+K_Z) Bell-Walsh
    Pauli-channel interferometry (zero SWAP on 3 isolated pairs), and Wimperis BB1 gain-error check.
    """
    jobs: List[DiagnosticJob] = []
    p90, m90 = fmt_rad(math.pi / 2), fmt_rad(-math.pi / 2)

    def mirror_layer(pairs: Sequence[Tuple[int, int]], depth_half: int) -> List[str]:
        # Ideal evolution: (U_fwd)^d -> central Pauli X on first qubit of each pair -> (U_fwd^dag)^d
        # Wait: let's keep exact deterministic target bitstring!
        # U_fwd = Ry(+90) a; Rx(+90) b; CZ(a,b). With d=1, U_fwd^dag (X_a) U_fwd:
        # Let's compute exact output in selftest, or use exact self-inverse mirror C^dag C = I (no central Pauli)
        # vs central Z_a (which commutes with CZ and maps Ry(-90) Z Ry(+90) = -X -> flips a from 0 to 1 deterministically!).
        # Actually Z = Y; X (zero Rz!). Even simpler: X_a commutes with nothing, wait:
        # Let's use U = Ry(+90) a; Rx(+90) b; CZ(a,b), central Pauli = none (target |00>) in arm A,
        # and depth 2 (U^2 -> (U^dag)^2, target |00>) in arm B! Both return |00> with exact P=1.000000!
        lines: List[str] = []
        for _ in range(depth_half):
            for a, b in pairs:
                lines.append(f"Ry({p90}) q[{a}]")
                lines.append(f"Rx({p90}) q[{b}]")
            lines.append(GLOBAL_BARRIER)
            for a, b in pairs:
                lines.append(f"CZ q[{a}], q[{b}]")
            lines.append(GLOBAL_BARRIER)
        # Central echo/barrier layer
        for _ in range(depth_half):
            for a, b in pairs:
                lines.append(f"CZ q[{a}], q[{b}]")
            lines.append(GLOBAL_BARRIER)
            for a, b in pairs:
                lines.append(f"Rx({m90}) q[{b}]")
                lines.append(f"Ry({m90}) q[{a}]")
            lines.append(GLOBAL_BARRIER)
        return lines

    # M5_01 (quick): 6Q Parallel Mirror RB (D=2 vs D=4, 3 isolated pairs simultaneously -> 6 CZ vs 12 CZ)
    # Tests layer error rate AND 6Q correlated crosstalk: P(000000) vs prod_k P_k(00)!
    m_qubits = [q for p in ISOLATED_PAIRS for q in p]  # [0,1,4,6,5,7]
    jobs.append(DiagnosticJob(
        job_id="M5_01_mirror_rb_6Q_parallel_D2_D4",
        module="M5",
        title="Reflections I: 6Q Parallel Mirror Circuit (D=2 vs D=4 on 3 Isolated Pairs)",
        profile="quick",
        allow_rz=False,
        cqasm=wrap_within_shot_ab(mirror_layer(ISOLATED_PAIRS, 1), mirror_layer(ISOLATED_PAIRS, 2), m_qubits,
                                  comment="M5_01: Parallel 6Q Mirror D=2 (arm A, 6 CZ) vs D=4 (arm B, 12 CZ); target=|0^6>"),
        n_bits=12,
        meta={"probe": "mirror_rb_6q", "pairs": [list(p) for p in ISOLATED_PAIRS], "meas_qubits": m_qubits,
              "depths_cz_per_pair": [2, 4]},
    ).finalize())

    # M5_02 (full): Serial Mirror RB on golden pair (4,6) (D=2 vs D=4) to compare serial vs parallel degradation
    jobs.append(DiagnosticJob(
        job_id="M5_02_mirror_rb_serial_pair46_D2_D4",
        module="M5",
        title="Reflections I: Serial Mirror Circuit Baseline on Pair (4,6) (D=2 vs D=4)",
        profile="full",
        allow_rz=False,
        cqasm=wrap_within_shot_ab(mirror_layer([(4, 6)], 1), mirror_layer([(4, 6)], 2), [4, 6],
                                  comment="M5_02: Isolated serial Mirror D=2 vs D=4 on (4,6) to compare against 6Q parallel"),
        n_bits=4,
        meta={"probe": "mirror_rb_serial", "pairs": [[4, 6]], "meas_qubits": [4, 6]},
    ).finalize())

    # M5_03 (quick): Two-Mirror (K_I + K_Z) Bell-Walsh Pauli Channel Interferometer on 3 native rungs (0 SWAP!)
    # Prepares |Phi+> on (a,b): Ry(+90) a; Ry(+90) b; CZ(a,b); Ry(-90) b.
    # Evolves idle t = 1.0 us (50 ticks):
    #   Arm A (Mirror K_I): bare idle (sensitive to coherent detuning + incoherent Pauli)
    #   Arm B (Mirror K_Z / echoed): midpoint X on qubit a (refocuses static Z detuning -> isolates incoherent Pauli!)
    # Uncomputes Bell pair: Ry(+90) b; CZ(a,b); Ry(-90) a; Ry(-90) b.
    # Outcome (b_a, b_b): 00=I, 01=X, 10=Z, 11=Y (exact Bell-state Pauli syndrome in ONE setting!).
    def two_mirror_arm(echo_mid: bool, ticks: int = 50) -> List[str]:
        lines: List[str] = []
        # Prepare |Phi+> on 3 native Bell rungs
        for a, b in ISOLATED_PAIRS:
            lines.append(f"Ry({p90}) q[{a}]")
            lines.append(f"Ry({p90}) q[{b}]")
        lines.append(GLOBAL_BARRIER)
        for a, b in ISOLATED_PAIRS:
            lines.append(f"CZ q[{a}], q[{b}]")
        lines.append(GLOBAL_BARRIER)
        for _, b in ISOLATED_PAIRS:
            lines.append(f"Ry({m90}) q[{b}]")
        lines.append(GLOBAL_BARRIER)
        if echo_mid:
            half = ticks // 2
            lines.extend(wait_all(half))
            lines.append(GLOBAL_BARRIER)
            for a, b in ISOLATED_PAIRS:
                lines.append(f"X q[{a}]")
                lines.append(f"X q[{b}]")
            lines.append(GLOBAL_BARRIER)
            lines.extend(wait_all(ticks - half))
            lines.append(GLOBAL_BARRIER)
            # Undo X⊗X before uncompute (or note X⊗X |Phi+> = |Phi+>, exact eigenstate +1!)
        else:
            lines.extend(wait_all(ticks))
            lines.append(GLOBAL_BARRIER)
        # Uncompute Bell pair
        for _, b in ISOLATED_PAIRS:
            lines.append(f"Ry({p90}) q[{b}]")
        lines.append(GLOBAL_BARRIER)
        for a, b in ISOLATED_PAIRS:
            lines.append(f"CZ q[{a}], q[{b}]")
        lines.append(GLOBAL_BARRIER)
        for a, b in ISOLATED_PAIRS:
            lines.append(f"Ry({m90}) q[{a}]")
            lines.append(f"Ry({m90}) q[{b}]")
        return lines

    jobs.append(DiagnosticJob(
        job_id="M5_03_two_mirror_KI_KZ_bell_walsh_6Q",
        module="M5",
        title="Reflections I: 6Q Two-Mirror (K_I vs Echoed K_Z) Bell-Walsh Pauli Interferometry",
        profile="quick",
        allow_rz=False,
        cqasm=wrap_within_shot_ab(two_mirror_arm(False, 50), two_mirror_arm(True, 50), m_qubits,
                                  comment="M5_03: 6Q Bell-Walsh Two-Mirror (1.0 us): Arm A=K_I (bare), Arm B=K_Z (X⊗X echo); 00=I,01=X,10=Z,11=Y"),
        n_bits=12,
        meta={"probe": "two_mirror_walsh", "pairs": [list(p) for p in ISOLATED_PAIRS], "meas_qubits": m_qubits,
              "t_ns": 1000},
    ).finalize())

    # M5_04a/b/c (v1.2, ported from FORTE-XRAY FM4): Alternating-sign linear equator 1Q pulse-area ladder
    # Uses paired (4k+1, 4k+3) x X90 within each shot with barriers between every X90 (preventing 1Q gate fusion):
    #   P1(4k+1) - P1(4k+3) = (1 - e01 - e10) * sin((4k+2)*pi*eps/2) + O(eps^3)
    # Exact first-order SIGNED O(eps) amplitude error estimator cancelling SPAM asymmetry & T1 midpoint drift!
    def _x90_train(n_pulses: int) -> List[str]:
        ls: List[str] = []
        for idx in range(n_pulses):
            ls.extend([f"X90 q[{i}]" for i in range(NUM_QUBITS)])
            if idx + 1 < n_pulses:
                ls.append(GLOBAL_BARRIER)
        return ls

    for suffix, n_a, n_b, prof in (
        ("a", 1, 3, "quick"),
        ("b", 9, 11, "quick"),
        ("c", 17, 19, "full"),
    ):
        jobs.append(DiagnosticJob(
            job_id=f"M5_04{suffix}_linear_1Q_amp_n{n_a}_n{n_b}_all9",
            module="M5",
            title=f"Signed Linear 1Q Pulse-Area Ladder ({n_a}x vs {n_b}x X90, all 9Q)",
            profile=prof,
            allow_rz=False,
            cqasm=wrap_within_shot_ab(_x90_train(n_a), _x90_train(n_b), list(range(NUM_QUBITS)),
                                      comment=f"M5_04{suffix}: Arm A={n_a}xX90 (+sin), Arm B={n_b}xX90 (-sin), all 9Q"),
            n_bits=18,
            meta={"probe": "linear_1q_amp", "n_a": n_a, "n_b": n_b, "n_mid": 0.5 * (n_a + n_b)},
        ).finalize())

    # M5_05..09 (v1.2, ported from FORTE-XRAY FM2): Exact unpooled per-pair native Bell fidelity lower bound
    # F_Phi+(e) >= (<XX>_e + <ZZ>_e) / 2 with ZERO spatial pooling and ZERO inter-job drift (XX -> reset -> ZZ)!
    def _native_bell_xx_zz_job(job_id: str, title: str, pairs: Sequence[Tuple[int, int]], prof: str) -> DiagnosticJob:
        mq = [q for pair in pairs for q in pair]
        def _bell_prep() -> List[str]:
            ls: List[str] = []
            for a, b in pairs:
                ls.append(f"Y90 q[{a}]")
                ls.append(f"mY90 q[{b}]")
            ls.append(GLOBAL_BARRIER)
            for a, b in pairs:
                ls.append(f"CZ q[{a}], q[{b}]")
            ls.append(GLOBAL_BARRIER)
            for _, b in pairs:
                ls.append(f"Y90 q[{b}]")
            return ls
        arm_xx = _bell_prep() + [GLOBAL_BARRIER] + [f"mY90 q[{q}]" for q in mq]
        arm_zz = _bell_prep()
        return DiagnosticJob(
            job_id=job_id,
            module="M5",
            title=title,
            profile=prof,
            allow_rz=False,
            cqasm=wrap_within_shot_ab(arm_xx, arm_zz, mq, comment=f"{job_id}: Arm A=XX, Arm B=ZZ on {list(pairs)}"),
            n_bits=2 * len(mq),
            meta={"probe": "bell_F_lb", "pairs": [list(p) for p in pairs], "meas_qubits": mq},
        ).finalize()

    jobs.append(_native_bell_xx_zz_job(
        "M5_05_bell_F_lower_bound_isolated",
        "Unpooled Native Bell Fidelity Lower Bound F>=(XX+ZZ)/2 (3 Isolated Pairs)",
        ISOLATED_PAIRS,
        "quick",
    ))
    for m_idx, edges in enumerate(EDGE_MATCHINGS, start=1):
        jobs.append(_native_bell_xx_zz_job(
            f"M5_0{5 + m_idx}_bell_F_LB_matching{m_idx}",
            f"Unpooled Native Bell Fidelity Lower Bound Matching {m_idx} ({list(edges)})",
            edges,
            "full",
        ))

    # M5_10..13 (v1.2, ported from FORTE-XRAY FM5): Same-pair complex (X, Y | b in {0,1}) 4xCZ phase demodulator
    # Prepares |++>, runs m=4 barrier-separated CZs (ideal CZ^4 = I), reads b in Z and a in X (Arm A) vs Y (Arm B).
    # Directly yields signed CZ conditional-phase error delta_CZ (deg/CZ) AND local Stark/flux Z-phase phi_a (deg/CZ)!
    m_cz_demod = 4
    for m_idx, edges in enumerate(EDGE_MATCHINGS, start=1):
        mq = [q for pair in edges for q in pair]
        prep_and_cz: List[str] = [f"Y90 q[{q}]" for q in mq] + [GLOBAL_BARRIER]
        for step in range(m_cz_demod):
            for a, b in edges:
                prep_and_cz.append(f"CZ q[{a}], q[{b}]")
            if step + 1 < m_cz_demod:
                prep_and_cz.append(GLOBAL_BARRIER)
        arm_x = prep_and_cz + [GLOBAL_BARRIER] + [f"mY90 q[{a}]" for a, _ in edges]
        arm_y = prep_and_cz + [GLOBAL_BARRIER] + [f"X90 q[{a}]" for a, _ in edges]
        jobs.append(DiagnosticJob(
            job_id=f"M5_{9 + m_idx}_CZ_quad_phase_matching{m_idx}",
            module="M5",
            title=f"Complex (X,Y|b) 4xCZ Conditional-Phase & Stark-Phase Demodulator Matching {m_idx}",
            profile="quick" if m_idx in (1, 2) else "full",
            allow_rz=False,
            cqasm=wrap_within_shot_ab(arm_x, arm_y, mq, comment=f"M5_{9+m_idx}: 4xCZ complex (X,Y|b) demod on {list(edges)}"),
            n_bits=2 * len(mq),
            meta={"probe": "cz_quad_phase", "edges": [list(e) for e in edges], "meas_qubits": mq, "m_cz": m_cz_demod},
        ).finalize())

    return jobs


def gen_m6_reflections_tails_memory_dd() -> List[DiagnosticJob]:
    """
    M6: Reflections II — Pulse/Flux Tails, Ringdown & Short-Timescale Memory:
      - K=8 reset-less lag-1 autocorrelation memory thermometer (q[4] clean vs q[5] memory-creep)
      - Coupler c_{1,4} reload & sub-us decay (AK1/AK2: tau = 0, 0.3, 1.0, 3.0 us)
      - Within-shot AB vs BA flux-tail order asymmetry & 4-arm Hadamard {I, Z1, Z4, Z1Z4} separation
      - XY8 vs XXbar8 DD & pulse-area reflection check (Wave O/P)
    """
    jobs: List[DiagnosticJob] = []
    p90, m90 = fmt_rad(math.pi / 2), fmt_rad(-math.pi / 2)

    # M6_01 (quick): K=8 Reset-Less Autocorrelation Memory Thermometer (Wave H) on q[4] & q[5] simultaneously!
    # 8 rounds of H -> measure -> wait(30) [600 ns ringdown] on q[4] (b[0..7]) and q[5] (b[8..15]) = 16 bits!
    rl_lines: List[str] = []
    for k in range(8):
        rl_lines.append(f"Ry({p90}) q[4]")
        rl_lines.append(f"Ry({p90}) q[5]")
        rl_lines.append(GLOBAL_BARRIER)
        rl_lines.append(f"b[{k}] = measure q[4]")
        rl_lines.append(f"b[{8 + k}] = measure q[5]")
        if k < 7:
            rl_lines.append(GLOBAL_BARRIER)
            rl_lines.extend(wait_all(RINGDOWN_TICKS))
            rl_lines.append(GLOBAL_BARRIER)
    jobs.append(DiagnosticJob(
        job_id="M6_01_resetless_K8_lag1_thermometer_q4_q5",
        module="M6",
        title="Reflections II: K=8 Reset-Less Lag-1 Autocorrelation Memory Thermometer (q[4] & q[5])",
        profile="quick",
        allow_rz=False,
        cqasm=build_cqasm(16, rl_lines,
                          "M6_01: 8-round reset-less H-measure (600 ns gap) on q[4] (b0..7) & q[5] (b8..15); detects memory creep"),
        n_bits=16,
        meta={"probe": "resetless_lag1_thermometer", "rounds": 8, "qA": 4, "qB": 5, "gap_ns": 600},
    ).finalize())

    # M6_02 (quick): Coupler c_{1,4} Reload Test (AK1 within-shot AB & BA):
    # Arm A (ctrl): X1; 5xCZ(1,4); X1; wait(15) [300 ns]
    # Arm B (reload): X1; 5xCZ(1,4); X1; 5xCZ(1,4)
    # Catches +13.19 pp transfer into (q[1]=0, q[4]=1) AND AB vs BA order-tail asymmetry (DEAD-165)!
    def reload_arm(second_train: bool, delay_ticks: int = 0) -> List[str]:
        lines = ["X q[1]", GLOBAL_BARRIER]
        for _ in range(5):
            lines.extend(["CZ q[1], q[4]", GLOBAL_BARRIER])
        if delay_ticks > 0:
            lines.extend(wait_all(delay_ticks))
            lines.append(GLOBAL_BARRIER)
        lines.extend(["X q[1]", GLOBAL_BARRIER])
        if second_train:
            for _ in range(5):
                lines.extend(["CZ q[1], q[4]", GLOBAL_BARRIER])
        else:
            lines.extend(wait_all(15))  # 300 ns = 5x60 ns
        return lines

    jobs.append(DiagnosticJob(
        job_id="M6_02_coupler_CZ14_reload_AB",
        module="M6",
        title="Reflections II: Coupler c_{1,4} Reload Transfer AB (Control -> Reset -> Reload)",
        profile="quick",
        allow_rz=False,
        cqasm=wrap_within_shot_ab(reload_arm(False, 0), reload_arm(True, 0), [1, 4],
                                  comment="M6_02: AK1 within-shot AB: ctrl (b0..1) vs reload (b2..3); checks P(q1=0,q4=1)"),
        n_bits=4,
        meta={"probe": "coupler_reload", "order": "AB", "delay_ns": 0, "meas_qubits": [1, 4]},
    ).finalize())

    jobs.append(DiagnosticJob(
        job_id="M6_03_coupler_CZ14_reload_BA",
        module="M6",
        title="Reflections II: Coupler c_{1,4} Reload Transfer BA (Counterbalanced Flux-Tail Check)",
        profile="quick",
        allow_rz=False,
        cqasm=wrap_within_shot_ab(reload_arm(True, 0), reload_arm(False, 0), [1, 4],
                                  comment="M6_03: AK1 counterbalanced BA: reload (b0..1) vs ctrl (b2..3); AB-BA detects flux tail"),
        n_bits=4,
        meta={"probe": "coupler_reload", "order": "BA", "delay_ns": 0, "meas_qubits": [1, 4]},
    ).finalize())

    # M6_04 (full): AK2 Sub-us Decay Timescale Sweep (tau = 300 ns [15 ticks] vs 3000 ns [150 ticks])
    jobs.append(DiagnosticJob(
        job_id="M6_04_coupler_CZ14_decay_300ns_vs_3us",
        module="M6",
        title="Reflections II: Coupler c_{1,4} Reload Sub-us Memory Decay (300 ns vs 3.0 us)",
        profile="full",
        allow_rz=False,
        cqasm=wrap_within_shot_ab(reload_arm(True, 15), reload_arm(True, 150), [1, 4],
                                  comment="M6_04: AK2 decay sweep: tau=300 ns (arm A) vs tau=3.0 us (arm B)"),
        n_bits=4,
        meta={"probe": "coupler_reload_decay", "tauA_ns": 300, "tauB_ns": 3000, "meas_qubits": [1, 4]},
    ).finalize())

    # M6_05 & M6_06 (full): 4-Arm Hadamard Phase Separation {I, Z1, Z4, Z1Z4} on CZ(1,4)-phase-CZ(1,4) (|10>)
    # Synthesizes Z via zero-Rz Clifford `X; Y` (= -iZ) and I via `X; X` (= I), matched duration & pulse count!
    # Separates coupler population P(00) from direct q[1]-q[4] exchange P(01) (Holographic Lullaby Module 2)!
    def hadamard_cz_arm(z1: bool, z4: bool) -> List[str]:
        lines = ["X q[1]", GLOBAL_BARRIER, "CZ q[1], q[4]", GLOBAL_BARRIER]
        # Matched 2-pulse Clifford Z vs I on both q[1] and q[4]
        lines.append("X q[1]")
        lines.append("X q[4]")
        lines.append(GLOBAL_BARRIER)
        lines.append("Y q[1]" if z1 else "X q[1]")
        lines.append("Y q[4]" if z4 else "X q[4]")
        lines.append(GLOBAL_BARRIER)
        lines.append("CZ q[1], q[4]")
        return lines

    jobs.append(DiagnosticJob(
        job_id="M6_05_CZ14_hadamard_I_vs_Z1",
        module="M6",
        title="Reflections II: CZ(1,4) Hadamard Phase Separation (I vs Z1, zero-Rz Clifford)",
        profile="full",
        allow_rz=False,
        cqasm=wrap_within_shot_ab(hadamard_cz_arm(False, False), hadamard_cz_arm(True, False), [1, 4],
                                  comment="M6_05: Hadamard phase arms I (arm A) vs Z1 (arm B) between two CZ(1,4) on |10>"),
        n_bits=4,
        meta={"probe": "cz14_hadamard", "arms": ("I", "Z1"), "meas_qubits": [1, 4]},
    ).finalize())

    jobs.append(DiagnosticJob(
        job_id="M6_06_CZ14_hadamard_Z4_vs_Z1Z4",
        module="M6",
        title="Reflections II: CZ(1,4) Hadamard Phase Separation (Z4 vs Z1Z4, zero-Rz Clifford)",
        profile="full",
        allow_rz=False,
        cqasm=wrap_within_shot_ab(hadamard_cz_arm(False, True), hadamard_cz_arm(True, True), [1, 4],
                                  comment="M6_06: Hadamard phase arms Z4 (arm A) vs Z1Z4 (arm B) between two CZ(1,4) on |10>"),
        n_bits=4,
        meta={"probe": "cz14_hadamard", "arms": ("Z4", "Z1Z4"), "meas_qubits": [1, 4]},
    ).finalize())

    # M6_07 (quick): XY8 vs Bare Idle (4.0 us) on Set A & Set B (DD color-noise & pulse-area check, Wave O/P)
    # 8 pulses with 25-tick (500 ns) spacing -> 4.0 us total!
    def dd_arm(qubits: Sequence[int], sequence: Sequence[str], gap_ticks: int = 24) -> List[str]:
        lines = [f"Ry({p90}) q[{q}]" for q in qubits] + [GLOBAL_BARRIER]
        if not sequence:
            lines.extend(wait_all(gap_ticks * 8 + 8))
        else:
            half = gap_ticks // 2
            lines.extend(wait_all(half))
            lines.append(GLOBAL_BARRIER)
            for idx, gate in enumerate(sequence):
                for q in qubits:
                    if gate == "Y":
                        lines.append(f"Ry({math.pi:.8f}) q[{q}]")
                    elif gate == "X":
                        lines.append(f"Rx({math.pi:.8f}) q[{q}]")
                    else:
                        lines.append(f"{gate} q[{q}]")
                lines.append(GLOBAL_BARRIER)
                lines.extend(wait_all(gap_ticks if idx < len(sequence) - 1 else (gap_ticks - half)))
                lines.append(GLOBAL_BARRIER)
        lines.extend([f"Ry({m90}) q[{q}]" for q in qubits])
        return lines

    xy8_seq = ("X", "Y", "X", "Y", "Y", "X", "Y", "X")
    xx_seq = ("X", "X", "X", "X", "X", "X", "X", "X")
    dd_qubits = [0, 2, 4, 6]  # 4 key qubits (includes q[0] +17 pp DD gain & q[2] 0 pp control!)
    jobs.append(DiagnosticJob(
        job_id="M6_07_DD_XY8_vs_XX8_4us",
        module="M6",
        title="Reflections II: Dynamical Decoupling XY8 vs XX8 Pulse-Area Check (4.0 us on q0,q2,q4,q6)",
        profile="quick",
        allow_rz=False,
        cqasm=wrap_within_shot_ab(dd_arm(dd_qubits, xy8_seq), dd_arm(dd_qubits, xx_seq), dd_qubits,
                                  comment="M6_07: Wave O/P DD check: XY8 (arm A) vs XX8 (arm B) at ~4 us on q[0,2,4,6]"),
        n_bits=8,
        meta={"probe": "dd_xy8_vs_xx8", "qubits": dd_qubits, "duration_us": 4.0},
    ).finalize())

    return jobs


def gen_m7_mcm_backaction_and_comeas() -> List[DiagnosticJob]:
    """
    M7: Directed MCM Backaction (all 24 edges in 7 zero-collision groups), Occupancy Blockade (X-MCM-X),
    Triple-Bit Co-Measurement Collapse & Staggered Readout (AK4/AN1/AN3), and Mid-MCM Hahn Echo Rescue (AC2).
    """
    jobs: List[DiagnosticJob] = []
    p90, m90 = fmt_rad(math.pi / 2), fmt_rad(-math.pi / 2)

    # M7_01..07: All 24 directed edges in 7 zero-collision groups!
    # Within each job: Arm A = spectators |0>, mcm(targets) -> wait(30) -> meas(spectators);
    #                  Arm B = spectators |1>, mcm(targets) -> wait(30) -> meas(spectators).
    # Quick includes G4_m2 (covers q4->q2, q5->q2, q0->q2) and G6_m7 (covers q8->q7, q4->q7, q5->q7);
    # Full includes all 7 groups = all 24 directed edges!
    for idx, (gname, m_targets, spectators) in enumerate(MCM_GROUPS, start=1):
        prof = "quick" if gname in ("G4_m2", "G6_m7") else "full"
        k_arm = len(m_targets) + len(spectators)

        def mcm_group_arm(excite_specs: bool, bit_offset: int) -> List[str]:
            lines: List[str] = []
            if excite_specs:
                for sq in spectators:
                    lines.append(f"X q[{sq}]")
            lines.append(GLOBAL_BARRIER)
            for j, mq in enumerate(m_targets):
                lines.append(f"b[{bit_offset + j}] = measure q[{mq}]")
            lines.append(GLOBAL_BARRIER)
            lines.extend(wait_all(RINGDOWN_TICKS))
            lines.append(GLOBAL_BARRIER)
            for j, sq in enumerate(spectators):
                lines.append(f"b[{bit_offset + len(m_targets) + j}] = measure q[{sq}]")
            return lines

        body = mcm_group_arm(False, 0) + [GLOBAL_BARRIER] + \
               [f"reset q[{i}]" for i in range(NUM_QUBITS)] + [GLOBAL_BARRIER] + \
               mcm_group_arm(True, k_arm)
        jobs.append(DiagnosticJob(
            job_id=f"M7_0{idx}_mcm_edges_{gname}",
            module="M7",
            title=f"Directed MCM Backaction Map Group {idx} ({gname}: {list(spectators)} -> mcm({list(m_targets)}))",
            profile=prof,
            allow_rz=False,
            cqasm=build_cqasm(2 * k_arm, body,
                              f"M7: Within-shot |0> vs |1> spectator MCM excitation transfer for {gname}"),
            n_bits=2 * k_arm,
            meta={"probe": "mcm_directed_map", "group": gname, "targets": list(m_targets),
                  "spectators": list(spectators), "k_arm": k_arm},
        ).finalize())

    # M7_08 (quick): AK4 Triple-Bit Co-Measurement Collapse + Occupancy Blockade on (q[2], q[4])
    # Arm A: X4 -> m(q2) -> wait(30) -> m(q4_late) [2 bits]
    # Arm B: X4 -> m(q2), m(q4_early) -> wait(30) -> m(q4_late) [3 bits] -> checks 92.6% (1,1)->0 collapse!
    # Packed in 1 within-shot job (5 bits total)!
    ak4_body = [
        "X q[4]", GLOBAL_BARRIER,
        "b[0] = measure q[2]", GLOBAL_BARRIER,
        *wait_all(RINGDOWN_TICKS), GLOBAL_BARRIER,
        "b[1] = measure q[4]", GLOBAL_BARRIER,
        *[f"reset q[{i}]" for i in range(NUM_QUBITS)], GLOBAL_BARRIER,
        "X q[4]", GLOBAL_BARRIER,
        "b[2] = measure q[2]",
        "b[3] = measure q[4]", GLOBAL_BARRIER,
        *wait_all(RINGDOWN_TICKS), GLOBAL_BARRIER,
        "b[4] = measure q[4]",
    ]
    jobs.append(DiagnosticJob(
        job_id="M7_08_AK4_comeas_triplebit_q2_q4",
        module="M7",
        title="AK4 Same-Time Co-Measurement & Triple-Bit (1,1)->0 Collapse on (q[2], q[4])",
        profile="quick",
        allow_rz=False,
        cqasm=build_cqasm(5, ak4_body,
                          "M7_08: Arm A=m(q2)->m(q4_l) [b0,b1]; Arm B=m(q2,q4_e)->m(q4_l) [b2,b3,b4]"),
        n_bits=5,
        meta={"probe": "ak4_triplebit", "bits": {"A_q2": 0, "A_q4l": 1, "B_q2": 2, "B_q4e": 3, "B_q4l": 4}},
    ).finalize())

    # M7_09 (full): AN1B Staggered Co-Measurement (dt = 400 ns [20 ticks]) on (q[2], q[4])
    # Uses active-qubit barrier so Quantify schedules overlapping staggered readout!
    an1_body = [
        "X q[4]",
        "barrier q[1, 2, 4, 5, 6, 8]",
        "b[0] = measure q[2]",
        "wait(20) q[4]",
        "b[1] = measure q[4]",
        "barrier q[1, 2, 4, 5, 6, 8]",
        *[f"wait({RINGDOWN_TICKS}) q[{q}]" for q in (1, 2, 4, 5, 6, 8)],
        "barrier q[1, 2, 4, 5, 6, 8]",
        "b[2] = measure q[4]",
    ]
    jobs.append(DiagnosticJob(
        job_id="M7_09_AN1B_staggered_ro_400ns_q2_q4",
        module="M7",
        title="AN1B Sub-Readout-Window Staggered Co-Measurement (dt = 400 ns on q[2], q[4])",
        profile="full",
        allow_rz=False,
        cqasm=build_cqasm(3, an1_body,
                          "M7_09: Starts m(q4_e) 400 ns after m(q2) to probe intra-800ns transition timing"),
        n_bits=3,
        meta={"probe": "an1b_staggered_ro", "dt_ns": 400, "bits": {"q2e": 0, "q4e": 1, "q4l": 2}},
    ).finalize())

    # M7_10 (quick): X-MCM-X Occupancy Blockade (q[2]=|0> vs |1>) & Mid-MCM Hahn Echo Rescue (AC2 on q[1],q[6])
    # Arm A: X4, q2=|0> -> m(q2) -> wait(30) -> m(q4)
    # Arm B: X4, X2 -> m(q2) -> wait(30) -> X2 -> m(q4) (|11> occupancy blockade!)
    occ_body = [
        "X q[4]", GLOBAL_BARRIER,
        "b[0] = measure q[2]", GLOBAL_BARRIER,
        *wait_all(RINGDOWN_TICKS), GLOBAL_BARRIER,
        "b[1] = measure q[4]", GLOBAL_BARRIER,
        *[f"reset q[{i}]" for i in range(NUM_QUBITS)], GLOBAL_BARRIER,
        "X q[4]", "X q[2]", GLOBAL_BARRIER,
        "b[2] = measure q[2]", GLOBAL_BARRIER,
        *wait_all(RINGDOWN_TICKS), GLOBAL_BARRIER,
        "X q[2]", GLOBAL_BARRIER,
        "b[3] = measure q[4]",
    ]
    jobs.append(DiagnosticJob(
        job_id="M7_10_XMCMX_occupancy_blockade_q2_q4",
        module="M7",
        title="X-MCM-X Occupancy-Blockade Mitigation Check (|10> vs |11> on q[4] <- mcm(q[2]))",
        profile="quick",
        allow_rz=False,
        cqasm=build_cqasm(4, occ_body,
                          "M7_10: Within-shot |10> (b0,b1) vs |11> occupancy-protected X-MCM-X (b2,b3)"),
        n_bits=4,
        meta={"probe": "xmcmx_blockade", "bits": {"A_q2": 0, "A_q4": 1, "B_q2": 2, "B_q4": 3}},
    ).finalize())

    # M7_11 (full): Mid-MCM Hahn Echo Rescue on q[1] & q[6] during measure q[4] (Wave AC2 +38.6 pp!)
    echo_mcm_body = [
        f"Ry({p90}) q[1]", f"Ry({p90}) q[6]",
        "barrier q[1, 4, 6]",
        "b[0] = measure q[4]",
        "wait(40) q[1]", "wait(40) q[6]",
        "barrier q[1, 4, 6]",
        f"Ry({m90}) q[1]", f"Ry({m90}) q[6]",
        "barrier q[1, 4, 6]",
        "b[1] = measure q[1]", "b[2] = measure q[6]",
        GLOBAL_BARRIER, *[f"reset q[{i}]" for i in range(NUM_QUBITS)], GLOBAL_BARRIER,
        f"Ry({p90}) q[1]", f"Ry({p90}) q[6]",
        "barrier q[1, 4, 6]",
        "b[3] = measure q[4]",
        "wait(19) q[1]", "X q[1]", "wait(19) q[1]",
        "wait(19) q[6]", "X q[6]", "wait(19) q[6]",
        "barrier q[1, 4, 6]",
        f"Ry({m90}) q[1]", f"Ry({m90}) q[6]",
        "barrier q[1, 4, 6]",
        "b[4] = measure q[1]", "b[5] = measure q[6]",
    ]
    jobs.append(DiagnosticJob(
        job_id="M7_11_mid_MCM_hahn_echo_rescue_q1_q6",
        module="M7",
        title="Mid-MCM Hahn Echo Coherence Rescue during measure q[4] (q[1], q[6])",
        profile="full",
        allow_rz=False,
        cqasm=build_cqasm(6, echo_mcm_body,
                          "M7_11: Arm A=no echo during m(q4) [b0..2]; Arm B=midpoint X-echo during m(q4) [b3..5]"),
        n_bits=6,
        meta={"probe": "mid_mcm_echo", "bits": {"A_q4": 0, "A_q1": 1, "A_q6": 2, "B_q4": 3, "B_q1": 4, "B_q6": 5}},
    ).finalize())

    return jobs


def gen_m8_system_packing_qec_and_drift() -> List[DiagnosticJob]:
    """
    M8: System Integration — bit[18] 3x3 Multiplexing + Shadow Sentinel, Mermin-3 Witness,
    Reset-Free Repetition Code (Span-1 vs Span-2 decoder comparison on identical shots), and Drift Canary.
    """
    jobs: List[DiagnosticJob] = []
    p90, m90 = fmt_rad(math.pi / 2), fmt_rad(-math.pi / 2)

    # M8_01 (quick): bit[18] 3x3 Spatial-Temporal Packing (3 isolated pairs x 3 reset-less Bell cycles = 9 circuits/shot!)
    # Uses Pauli-frame tracking across cycles (no reset, 600 ns ringdown).
    pack_lines: List[str] = []
    for cyc in range(3):
        for a, b in ISOLATED_PAIRS:
            pack_lines.append(f"Ry({p90}) q[{a}]")
            pack_lines.append(f"Ry({p90}) q[{b}]")
        pack_lines.append(GLOBAL_BARRIER)
        for a, b in ISOLATED_PAIRS:
            pack_lines.append(f"CZ q[{a}], q[{b}]")
        pack_lines.append(GLOBAL_BARRIER)
        for _, b in ISOLATED_PAIRS:
            pack_lines.append(f"Ry({m90}) q[{b}]")
        pack_lines.append(GLOBAL_BARRIER)
        for pi, (a, b) in enumerate(ISOLATED_PAIRS):
            base = cyc * 6 + pi * 2
            pack_lines.append(f"b[{base}] = measure q[{a}]")
            pack_lines.append(f"b[{base + 1}] = measure q[{b}]")
        if cyc < 2:
            pack_lines.append(GLOBAL_BARRIER)
            pack_lines.extend(wait_all(RINGDOWN_TICKS))
            pack_lines.append(GLOBAL_BARRIER)
    jobs.append(DiagnosticJob(
        job_id="M8_01_bit18_3x3_resetless_packing",
        module="M8",
        title="System: bit[18] 3x3 Spatial-Temporal Reset-Less Bell Packing (9 Circuits/Shot)",
        profile="quick",
        allow_rz=False,
        cqasm=build_cqasm(18, pack_lines,
                          "M8_01: 3 isolated pairs x 3 reset-less cycles (600 ns ringdown, 18 classical bits)"),
        n_bits=18,
        meta={"probe": "bit18_packing", "pairs": [list(p) for p in ISOLATED_PAIRS], "cycles": 3},
    ).finalize())

    # M8_02 (quick): Duration-Matched Shadow Sentinel Crosstalk Test (v1.1 fix: BOTH arms 1,760 ns on q[4]!)
    # Arm A: X q[4] -> wait(88) [1760 ns] -> meas q[4], q[8] (b[0], b[1])
    # Arm B: X q[4], Ry(+90) q[8] -> wait(16) [320 ns] -> Ry(-90) q[8] -> meas q[8] (800 ns) || wait(40) q[4] -> wait(30) [600 ns] -> meas q[4] (b[3])
    # Live-verified on Tuna-9 (Project 891271, 2026-12-14): Delta = +0.073 +/- 0.264 pp (z = +0.28 sigma, zero crosstalk!).
    sent_body_ab = [
        "X q[4]", GLOBAL_BARRIER, *wait_all(88), GLOBAL_BARRIER,
        "b[0] = measure q[4]", "b[1] = measure q[8]", GLOBAL_BARRIER,
        *[f"reset q[{i}]" for i in range(NUM_QUBITS)], GLOBAL_BARRIER,
        "X q[4]", f"Ry({p90}) q[8]", GLOBAL_BARRIER,
        *wait_all(16), GLOBAL_BARRIER,
        f"Ry({m90}) q[8]", GLOBAL_BARRIER,
        "b[2] = measure q[8]", "wait(40) q[4]", GLOBAL_BARRIER,
        *wait_all(RINGDOWN_TICKS), GLOBAL_BARRIER,
        "b[3] = measure q[4]",
    ]
    jobs.append(DiagnosticJob(
        job_id="M8_02_shadow_sentinel_q8_vs_q4",
        module="M8",
        title="System: Duration-Matched (1760 ns) Shadow Sentinel q[8] Crosstalk Audit on q[4] (AB)",
        profile="quick",
        allow_rz=False,
        cqasm=build_cqasm(4, sent_body_ab,
                          "M8_02: Duration-matched 1760 ns Arm A=bare q[4] (b0); Arm B=q[4] (b3) with concurrent q[8] sentinel (b2)"),
        n_bits=4,
        meta={"probe": "shadow_sentinel", "duration_ns": 1760, "bits": {"q4_alone": 0, "q8_idle": 1, "q8_sentinel": 2, "q4_with_sentinel": 3}},
    ).finalize())

    sent_body_ba = [
        "X q[4]", f"Ry({p90}) q[8]", GLOBAL_BARRIER,
        *wait_all(16), GLOBAL_BARRIER,
        f"Ry({m90}) q[8]", GLOBAL_BARRIER,
        "b[0] = measure q[8]", "wait(40) q[4]", GLOBAL_BARRIER,
        *wait_all(RINGDOWN_TICKS), GLOBAL_BARRIER,
        "b[1] = measure q[4]", GLOBAL_BARRIER,
        *[f"reset q[{i}]" for i in range(NUM_QUBITS)], GLOBAL_BARRIER,
        "X q[4]", GLOBAL_BARRIER, *wait_all(88), GLOBAL_BARRIER,
        "b[2] = measure q[4]", "b[3] = measure q[8]",
    ]
    jobs.append(DiagnosticJob(
        job_id="M8_02b_shadow_sentinel_q8_vs_q4_BA",
        module="M8",
        title="System: Counterbalanced Duration-Matched (1760 ns) Shadow Sentinel q[8] Audit (BA)",
        profile="full",
        allow_rz=False,
        cqasm=build_cqasm(4, sent_body_ba,
                          "M8_02b: Counterbalanced BA partner for M8_02 duration-matched Shadow Sentinel"),
        n_bits=4,
        meta={"probe": "shadow_sentinel_ba", "duration_ns": 1760, "bits": {"q8_sentinel": 0, "q4_with_sentinel": 1, "q4_alone": 2, "q8_idle": 3}},
    ).finalize())

    # M8_03 & M8_04 (quick): Mermin-3 Witness on {q[1], q[4], q[6]} (0 Rz, native 2-CZ GHZ!)
    # Prepare |GHZ_3> = (|000> + |111>)/sqrt(2) on (1,4,6) with center q[4]:
    #   Ry(+90) 4; Ry(+90) 1; Ry(+90) 6; CZ(4,1); CZ(4,6); Ry(-90) 1; Ry(-90) 6.
    # For |GHZ_3>: <XXX> = +1, <XYY> = -1, <YXY> = -1, <YYX> = -1 -> M = <XXX> - <XYY> - <YXY> - <YYX> = 4.0!
    # Pack 2 settings per job via within-shot A->reset->B -> all 4 Mermin-3 settings in JUST 2 JOBS!
    def ghz3_basis(b1: str, b4: str, b6: str) -> List[str]:
        lines = [
            f"Ry({p90}) q[4]", f"Ry({p90}) q[1]", f"Ry({p90}) q[6]",
            GLOBAL_BARRIER,
            "CZ q[4], q[1]", GLOBAL_BARRIER, "CZ q[4], q[6]", GLOBAL_BARRIER,
            f"Ry({m90}) q[1]", f"Ry({m90}) q[6]", GLOBAL_BARRIER,
        ]
        for q, bas in ((1, b1), (4, b4), (6, b6)):
            lines.append(f"Ry({m90}) q[{q}]" if bas == "X" else f"Rx({p90}) q[{q}]")
        return lines

    jobs.append(DiagnosticJob(
        job_id="M8_03_mermin3_XXX_XYY_q146",
        module="M8",
        title="System: Zero-Rz Mermin-3 Entanglement Witness Part 1 (XXX & XYY on q1,q4,q6)",
        profile="quick",
        allow_rz=False,
        cqasm=wrap_within_shot_ab(ghz3_basis("X", "X", "X"), ghz3_basis("X", "Y", "Y"), [1, 4, 6],
                                  comment="M8_03: Mermin-3 settings XXX (b0..2, ideal +1) & XYY (b3..5, ideal -1)"),
        n_bits=6,
        meta={"probe": "mermin3", "part": 1, "qubits": [1, 4, 6], "settings": ["XXX", "XYY"]},
    ).finalize())

    jobs.append(DiagnosticJob(
        job_id="M8_04_mermin3_YXY_YYX_q146",
        module="M8",
        title="System: Zero-Rz Mermin-3 Entanglement Witness Part 2 (YXY & YYX on q1,q4,q6)",
        profile="quick",
        allow_rz=False,
        cqasm=wrap_within_shot_ab(ghz3_basis("Y", "X", "Y"), ghz3_basis("Y", "Y", "X"), [1, 4, 6],
                                  comment="M8_04: Mermin-3 settings YXY (b0..2, ideal -1) & YYX (b3..5, ideal -1)"),
        n_bits=6,
        meta={"probe": "mermin3", "part": 2, "qubits": [1, 4, 6], "settings": ["YXY", "YYX"]},
    ).finalize())

    # M8_05 & M8_06 (full): Reset-Free Repetition Code R=4 on healthy 5Q snake (D0=5, A0=2, D1=4, A1=6, D2=8)
    # Enables zero-drift paired comparison of Span-1 (m_t^m_{t-1}) vs Span-2 (m_t^m_{t-2}) decoding on IDENTICAL shots!
    # Total bits: 4 rounds * 2 ancillas + 3 final data = 11 bits (<= 18!).
    def rep_code_r4(init_one: bool) -> str:
        d0, a0, d1, a1, d2 = HEALTHY_5Q_SNAKE
        lines: List[str] = []
        if init_one:
            lines.extend([f"X q[{d0}]", f"X q[{d1}]", f"X q[{d2}]", GLOBAL_BARRIER])
        bit_idx = 0
        for r in range(4):
            # ZZ parity checks onto A0=(D0,D1) and A1=(D1,D2) without resetting ancillas!
            lines.extend([f"Ry({p90}) q[{a0}]", f"Ry({p90}) q[{a1}]", GLOBAL_BARRIER])
            lines.extend([f"CZ q[{d0}], q[{a0}]", f"CZ q[{d2}], q[{a1}]", GLOBAL_BARRIER])
            lines.extend([f"CZ q[{d1}], q[{a0}]", GLOBAL_BARRIER])
            lines.extend([f"CZ q[{d1}], q[{a1}]", GLOBAL_BARRIER])
            lines.extend([f"Ry({m90}) q[{a0}]", f"Ry({m90}) q[{a1}]", GLOBAL_BARRIER])
            lines.append(f"b[{bit_idx}] = measure q[{a0}]")
            lines.append(f"b[{bit_idx + 1}] = measure q[{a1}]")
            bit_idx += 2
            lines.append(GLOBAL_BARRIER)
            lines.extend(wait_all(RINGDOWN_TICKS))
            lines.append(GLOBAL_BARRIER)
        lines.append(f"b[{bit_idx}] = measure q[{d0}]")
        lines.append(f"b[{bit_idx + 1}] = measure q[{d1}]")
        lines.append(f"b[{bit_idx + 2}] = measure q[{d2}]")
        return build_cqasm(11, lines,
                           f"M8: Reset-free d=3 R=4 repetition code on {list(HEALTHY_5Q_SNAKE)}, init={'|111>' if init_one else '|000>'}")

    jobs.append(DiagnosticJob(
        job_id="M8_05_resetfree_repcode_R4_000",
        module="M8",
        title="System: Reset-Free d=3 R=4 Repetition Code |000> (Span-1 vs Span-2 Decoder Audit)",
        profile="full",
        allow_rz=False,
        cqasm=rep_code_r4(False),
        n_bits=11,
        meta={"probe": "resetfree_qec", "init": "000", "rounds": 4, "snake": list(HEALTHY_5Q_SNAKE)},
    ).finalize())

    jobs.append(DiagnosticJob(
        job_id="M8_06_resetfree_repcode_R4_111",
        module="M8",
        title="System: Reset-Free d=3 R=4 Repetition Code |111> (Span-1 vs Span-2 Decoder Audit)",
        profile="full",
        allow_rz=False,
        cqasm=rep_code_r4(True),
        n_bits=11,
        meta={"probe": "resetfree_qec", "init": "111", "rounds": 4, "snake": list(HEALTHY_5Q_SNAKE)},
    ).finalize())

    # M8_07..09 (full): Interleaved Stationarity / Seismology Canaries (tests job-level SD vs shot noise, DEAD-135/161)
    # Identical 3.0 us T1 on all 9Q repeated 3 times across the run!
    for rep in (1, 2, 3):
        drift_body = [f"X q[{i}]" for i in range(NUM_QUBITS)] + [GLOBAL_BARRIER] + wait_all(150) + \
                     [GLOBAL_BARRIER] + [f"b[{i}] = measure q[{i}]" for i in range(NUM_QUBITS)]
        jobs.append(DiagnosticJob(
            job_id=f"M8_0{6 + rep}_seismology_drift_canary_rep{rep}",
            module="M8",
            title=f"System: Interleaved All-9 Non-Stationarity Canary (Rep {rep}/3, 3.0 us T1)",
            profile="full",
            allow_rz=False,
            cqasm=build_cqasm(9, drift_body, f"M8: Stationarity/RTN canary rep {rep}/3 (3.0 us T1 on all 9Q)"),
            n_bits=9,
            meta={"probe": "drift_canary", "rep": rep, "t_us": 3.0},
        ).finalize())

    return jobs


def build_suite(profile: str = "quick", include_overlap_regression: bool = False) -> List[DiagnosticJob]:
    """Assemble ordered suite with Start/End M0 brackets and interleaved drift canaries."""
    all_jobs: List[DiagnosticJob] = []
    all_jobs.extend(gen_m0_brackets("START", "quick"))
    all_jobs.extend(gen_m1_isa_parity_and_reset(include_overlap_regression))
    all_jobs.extend(gen_m2_temperature_t1_and_cooler())
    all_jobs.extend(gen_m3_ramsey_echo_zz())
    all_jobs.extend(gen_m4_plasmon_leakage_screen())
    all_jobs.extend(gen_m5_reflections_mirrors_and_bb1())
    all_jobs.extend(gen_m6_reflections_tails_memory_dd())
    all_jobs.extend(gen_m7_mcm_backaction_and_comeas())
    all_jobs.extend(gen_m8_system_packing_qec_and_drift())
    all_jobs.extend(gen_m0_brackets("END", "quick"))

    if profile == "quick":
        selected = [j for j in all_jobs if j.profile == "quick"]
    elif profile == "full":
        selected = all_jobs
    else:
        raise ValueError(f"Unknown profile: {profile}")

    # Interleave drift canaries evenly in full profile so they truly span the whole run
    if profile == "full":
        canaries = [j for j in selected if j.meta.get("probe") == "drift_canary"]
        others = [j for j in selected if j.meta.get("probe") != "drift_canary"]
        if len(canaries) == 3 and len(others) > 6:
            n = len(others)
            ordered = (
                others[:1] + [canaries[0]] +
                others[1:n // 2] + [canaries[1]] +
                others[n // 2:-1] + [canaries[2]] +
                others[-1:]
            )
            return ordered
    return selected


# =============================================================================
# 3. Static Firewall Verifier & Exact Statevector Self-Test
# =============================================================================

def audit_cqasm_firewalls(job: DiagnosticJob) -> List[str]:
    """Verify every Tuna-9 hardware/compiler rule (DEAD-60..168) on a generated circuit."""
    errors: List[str] = []
    cq = job.cqasm
    if not job.allow_rz and re.search(r"\bRz\s*\(", cq, re.I):
        errors.append(f"{job.job_id}: Forbidden Rz gate in zero-Rz module ({job.module})")

    m_bit = re.search(r"^bit\[(\d+)\]\s+b$", cq, re.M)
    if not m_bit:
        errors.append(f"{job.job_id}: Missing bit[N] declaration")
    else:
        nb = int(m_bit.group(1))
        if nb != job.n_bits or nb > MAX_CLASSICAL_BITS:
            errors.append(f"{job.job_id}: Invalid bit count {nb} (expected {job.n_bits}, max {MAX_CLASSICAL_BITS})")

    # Check native CZ edges, 5-deg quantization, bit bounds, and >=600 ns ringdown between same-qubit measures
    ticks_since_meas: Dict[int, int] = {}
    used_bits: Set[int] = set()
    for raw in cq.splitlines():
        line = raw.strip()
        if not line or line.startswith(("//", "version", "qubit", "bit")):
            continue
        m_cz = re.match(r"^CZ\s+q\[(\d+)\]\s*,\s*q\[(\d+)\]$", line)
        if m_cz:
            a, b = int(m_cz.group(1)), int(m_cz.group(2))
            if (min(a, b), max(a, b)) not in NATIVE_EDGE_SET:
                errors.append(f"{job.job_id}: Non-native CZ edge ({a},{b})")
            for qm in list(ticks_since_meas):
                ticks_since_meas[qm] += 3
            continue
        m_rot = re.match(r"^R[xyz]\(([^)]+)\)\s+q\[(\d+)\]$", line)
        if m_rot:
            deg = math.degrees(float(m_rot.group(1)))
            if abs(deg - round(deg / 5.0) * 5.0) > 1e-3:
                errors.append(f"{job.job_id}: Angle {deg:.4f} deg not on 5-deg grid")
            for qm in list(ticks_since_meas):
                ticks_since_meas[qm] += 1
            continue
        m_w = re.match(r"^wait\((\d+)\)\s+q\[(\d+)\]$", line)
        if m_w:
            t, q = int(m_w.group(1)), int(m_w.group(2))
            if q in ticks_since_meas:
                ticks_since_meas[q] += t
            continue
        if line.startswith("reset "):
            m_r = re.match(r"^reset\s+q\[(\d+)\]$", line)
            if m_r:
                ticks_since_meas.pop(int(m_r.group(1)), None)
            continue
        m_m = re.match(r"^b\[(\d+)\]\s*=\s*measure\s+q\[(\d+)\]$", line)
        if m_m:
            bi, q = int(m_m.group(1)), int(m_m.group(2))
            if bi >= job.n_bits or bi in used_bits:
                errors.append(f"{job.job_id}: Invalid/duplicate bit index b[{bi}]")
            used_bits.add(bi)
            if not job.meta.get("intentional_overlap"):
                if q in ticks_since_meas and ticks_since_meas[q] < RINGDOWN_TICKS:
                    errors.append(f"{job.job_id}: DEAD-67 ringdown violation on q[{q}] ({ticks_since_meas[q]*20} ns < 600 ns)")
            ticks_since_meas[q] = 0
            continue
        # Basic 1Q gates
        if re.match(r"^(X|Y|Z|H|S|Sdag|X90|mX90|Y90|mY90)\s+q\[(\d+)\]$", line):
            for qm in list(ticks_since_meas):
                ticks_since_meas[qm] += 1
            continue
        if line.startswith("barrier "):
            continue
        errors.append(f"{job.job_id}: Unrecognized cQASM 3.0 statement: {line}")
    return errors


def _simulate_ideal_cqasm(cqasm: str, sz_sign: int = +1) -> Dict[int, float]:
    """
    Lightweight exact 9-qubit density-matrix/statevector simulator (using numpy) for unit testing
    ideal outcome marginals P(b[i]=1) of all non-branching diagnostic circuits.
    Handles mid-circuit projective measurements and resets cleanly via exact Born sampling (deterministic seed)
    or pure statevector for single-segment / reset-separated segments.
    """
    import numpy as np

    # Split into reset-separated independent segments (valid when all qubits are reset between segments!)
    I2 = np.eye(2, dtype=np.complex128)
    X2 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    Y2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    Z2 = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    H2 = np.array([[1, 1], [1, -1]], dtype=np.complex128) / math.sqrt(2)

    def rx(th: float):
        return math.cos(th / 2) * I2 - 1j * math.sin(th / 2) * X2

    def ry(th: float):
        return math.cos(th / 2) * I2 - 1j * math.sin(th / 2) * Y2

    def rz(th: float):
        t = sz_sign * th
        return np.array([[np.exp(-0.5j * t), 0], [0, np.exp(0.5j * t)]], dtype=np.complex128)

    def apply_1q(state, U, q):
        st = state.reshape([2] * NUM_QUBITS)
        st = np.tensordot(U, st, axes=([1], [q]))
        st = np.moveaxis(st, 0, q)
        return st.reshape(-1)

    def apply_cz(state, a, b):
        st = state.reshape([2] * NUM_QUBITS)
        idx = [slice(None)] * NUM_QUBITS
        idx[a] = 1
        idx[b] = 1
        st[tuple(idx)] *= -1.0
        return st.reshape(-1)

    def p_one(state, q) -> float:
        st = state.reshape([2] * NUM_QUBITS)
        idx = [slice(None)] * NUM_QUBITS
        idx[q] = 1
        return float(np.sum(np.abs(st[tuple(idx)]) ** 2))

    # For ideal circuits where mid-circuit measurements occur on computational basis states (or full reset between arms)
    state = np.zeros(1 << NUM_QUBITS, dtype=np.complex128)
    state[0] = 1.0
    bit_p1: Dict[int, float] = {}
    reset_seen: Set[int] = set()

    for raw in cqasm.splitlines():
        line = raw.strip()
        if not line or line.startswith(("//", "version", "qubit", "bit", "barrier", "wait(")):
            continue
        if line.startswith("reset "):
            m = re.match(r"^reset\s+q\[(\d+)\]$", line)
            reset_seen.add(int(m.group(1)))
            if len(reset_seen) == NUM_QUBITS:
                state = np.zeros(1 << NUM_QUBITS, dtype=np.complex128)
                state[0] = 1.0
                reset_seen.clear()
            continue
        if reset_seen:
            # Partial reset (e.g., M2_04 reset q[1]): trace out & project to |0> on reset qubits
            # For M2_04 ideal state is |1> on q[1], |1> on q[4] -> product state, exact reset works by summing
            st = state.reshape([2] * NUM_QUBITS)
            for rq in reset_seen:
                # Project probability into |0> for product-state check
                idx0 = [slice(None)] * NUM_QUBITS; idx0[rq] = 0
                idx1 = [slice(None)] * NUM_QUBITS; idx1[rq] = 1
                if np.sum(np.abs(st[tuple(idx1)]) ** 2) > np.sum(np.abs(st[tuple(idx0)]) ** 2):
                    st[tuple(idx0)] = st[tuple(idx1)]
                st[tuple(idx1)] = 0.0
            state = st.reshape(-1)
            state /= np.linalg.norm(state)
            reset_seen.clear()

        m_m = re.match(r"^b\[(\d+)\]\s*=\s*measure\s+q\[(\d+)\]$", line)
        if m_m:
            bi, q = int(m_m.group(1)), int(m_m.group(2))
            bit_p1[bi] = p_one(state, q)
            continue
        m_cz = re.match(r"^CZ\s+q\[(\d+)\]\s*,\s*q\[(\d+)\]$", line)
        if m_cz:
            state = apply_cz(state, int(m_cz.group(1)), int(m_cz.group(2)))
            continue
        m_rot = re.match(r"^R([xyz])\(([^)]+)\)\s+q\[(\d+)\]$", line)
        if m_rot:
            ax, ang, q = m_rot.group(1), float(m_rot.group(2)), int(m_rot.group(3))
            U = rx(ang) if ax == "x" else (ry(ang) if ax == "y" else rz(ang))
            state = apply_1q(state, U, q)
            continue
        m_1q = re.match(r"^(X|Y|Z|H|S|Sdag|X90|mX90|Y90|mY90)\s+q\[(\d+)\]$", line)
        if m_1q:
            g, q = m_1q.group(1), int(m_1q.group(2))
            gate_map = {
                "X": X2, "Y": Y2, "Z": Z2, "H": H2,
                "S": rz(math.pi / 2), "Sdag": rz(-math.pi / 2),
                "X90": rx(math.pi / 2), "mX90": rx(-math.pi / 2),
                "Y90": ry(math.pi / 2), "mY90": ry(-math.pi / 2),
            }
            state = apply_1q(state, gate_map[g], q)
            continue
    return bit_p1


def run_selftest() -> int:
    """Validate syntax, Tuna-9 hardware firewalls, coverage of all 12/24 edges, and ideal quantum outcomes."""
    quick = build_suite("quick")
    full = build_suite("full", include_overlap_regression=True)
    print(f"[SELFTEST] Built profiles: quick={len(quick)} jobs, full={len(full)} jobs (incl. optional DEAD-67 check)")

    # 1. Static firewall audit on every circuit
    all_errs: List[str] = []
    for j in full:
        all_errs.extend(audit_cqasm_firewalls(j))
    assert not all_errs, "Firewall audit failures:\n" + "\n".join(all_errs)
    print(f"[SELFTEST] PASS 1/4: Static firewall audit ({len(full)}/{len(full)} circuits, 0 errors)")

    # 2. Verify full edge coverage: 12 undirected edges in M4 matchings, 24 directed edges in M7 groups
    m4_edges = {tuple(sorted(e)) for m in EDGE_MATCHINGS for e in m}
    assert m4_edges == NATIVE_EDGE_SET, f"Missing edges in M4: {NATIVE_EDGE_SET - m4_edges}"
    m7_dir: Set[Tuple[int, int]] = set()
    for _, targets, specs in MCM_GROUPS:
        for s in specs:
            # Verify each spectator connects to EXACTLY ONE target in this group (zero collision!)
            adj = [t for t in targets if (min(s, t), max(s, t)) in NATIVE_EDGE_SET]
            assert len(adj) == 1, f"Spectator q[{s}] has {len(adj)} targets in {targets}"
            m7_dir.add((s, adj[0]))
    expected_dir = {(u, v) for u, v in NATIVE_EDGES} | {(v, u) for u, v in NATIVE_EDGES}
    assert m7_dir == expected_dir, f"Missing directed edges in M7: {expected_dir - m7_dir}"
    print("[SELFTEST] PASS 2/4: Topology coverage (12/12 native couplers in M4, 24/24 zero-collision MCM edges in M7)")

    # 3. Verify exact ideal statevector expectations on key circuits
    by_id = {j.job_id: j for j in full}
    try:
        # M0 bracket: b0..8 = 0, b9..17 = 1
        p = _simulate_ideal_cqasm(by_id["M0_START_spam_latch_bracket"].cqasm)
        assert all(p[i] < 1e-9 for i in range(9)) and all(p[9 + i] > 1 - 1e-9 for i in range(9))

        # M1 parity: RH (+1) gives A=0, B=1; LH (-1) gives A=1, B=0
        p_rh = _simulate_ideal_cqasm(by_id["M1_01_parity_param_all9"].cqasm, sz_sign=+1)
        p_lh = _simulate_ideal_cqasm(by_id["M1_01_parity_param_all9"].cqasm, sz_sign=-1)
        assert all(p_rh[i] < 1e-9 for i in range(9)) and all(p_rh[9 + i] > 1 - 1e-9 for i in range(9))
        assert all(p_lh[i] > 1 - 1e-9 for i in range(9)) and all(p_lh[9 + i] < 1e-9 for i in range(9))

        # M4_01 plasmon 1Q complement pair: Arm A (|1>) = 1.0, Arm B (|0>) = 0.0 -> ideal delta_IX = 0.0
        p = _simulate_ideal_cqasm(by_id["M4_01_plasmon_1Q_DRAG_stress_deltaIX_all9"].cqasm)
        assert all(abs((p[i] + p[9 + i] - 1.0)) < 1e-9 for i in range(9))

        # M5_01 Mirror RB 6Q: exact identity -> all 12 bits = 0.0
        p = _simulate_ideal_cqasm(by_id["M5_01_mirror_rb_6Q_parallel_D2_D4"].cqasm)
        assert all(p[i] < 1e-9 for i in range(12))

        # M5_03 Two-Mirror (K_I + K_Z) 6Q Bell-Walsh: exact identity -> all 12 bits = 0.0
        p = _simulate_ideal_cqasm(by_id["M5_03_two_mirror_KI_KZ_bell_walsh_6Q"].cqasm)
        assert all(p[i] < 1e-9 for i in range(12))

        # M6_02 Reload ideal: Arm A (X;5CZ;X -> |00>) = 0, Arm B (X;5CZ;X;5CZ -> |00>) = 0
        p = _simulate_ideal_cqasm(by_id["M6_02_coupler_CZ14_reload_AB"].cqasm)
        assert all(p[i] < 1e-9 for i in range(4))

        # M6_07 DD XY8 vs XX8: ideal |+> -> |0> on all 8 bits
        p = _simulate_ideal_cqasm(by_id["M6_07_DD_XY8_vs_XX8_4us"].cqasm)
        assert all(p[i] < 1e-9 for i in range(8))

        # M8_03/04 Mermin-3: verify exact parity expectations XXX=+1, XYY=YXY=YYX=-1 -> M = +4.0!
        import numpy as np
        def ghz_expectation(cq_arm: Sequence[str], qubits: Sequence[int]) -> float:
            # Build single-arm statevector
            I2 = np.eye(2, dtype=np.complex128)
            X2 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
            Y2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
            st = np.zeros(1 << NUM_QUBITS, dtype=np.complex128); st[0] = 1.0
            for ln in cq_arm:
                ln = ln.strip()
                if not ln or ln.startswith(("barrier", "wait")): continue
                mc = re.match(r"^CZ\s+q\[(\d+)\]\s*,\s*q\[(\d+)\]$", ln)
                if mc:
                    a, b = int(mc.group(1)), int(mc.group(2))
                    s = st.reshape([2] * NUM_QUBITS)
                    idx = [slice(None)] * NUM_QUBITS; idx[a] = 1; idx[b] = 1; s[tuple(idx)] *= -1
                    st = s.reshape(-1)
                mr = re.match(r"^R([xy])\(([^)]+)\)\s+q\[(\d+)\]$", ln)
                if mr:
                    ax, th, q = mr.group(1), float(mr.group(2)), int(mr.group(3))
                    U = math.cos(th/2)*I2 - 1j*math.sin(th/2)*(X2 if ax=="x" else Y2)
                    s = st.reshape([2] * NUM_QUBITS)
                    s = np.moveaxis(np.tensordot(U, s, axes=([1], [q])), 0, q)
                    st = s.reshape(-1)
            probs = np.abs(st) ** 2
            exp = 0.0
            for bits_int, pr in enumerate(probs):
                if pr < 1e-12: continue
                parity = 1
                for q in qubits:
                    if (bits_int >> (NUM_QUBITS - 1 - q)) & 1:
                        parity *= -1
                exp += parity * pr
            return float(exp)

        p90, m90 = fmt_rad(math.pi / 2), fmt_rad(-math.pi / 2)
        def mk_m3(b1, b4, b6):
            ls = [f"Ry({p90}) q[4]", f"Ry({p90}) q[1]", f"Ry({p90}) q[6]", "CZ q[4], q[1]", "CZ q[4], q[6]",
                  f"Ry({m90}) q[1]", f"Ry({m90}) q[6]"]
            for q, bas in ((1, b1), (4, b4), (6, b6)):
                ls.append(f"Ry({m90}) q[{q}]" if bas == "X" else f"Rx({p90}) q[{q}]")
            return ls
        m_val = ghz_expectation(mk_m3("X", "X", "X"), (1, 4, 6)) \
              - ghz_expectation(mk_m3("X", "Y", "Y"), (1, 4, 6)) \
              - ghz_expectation(mk_m3("Y", "X", "Y"), (1, 4, 6)) \
              - ghz_expectation(mk_m3("Y", "Y", "X"), (1, 4, 6))
        assert abs(m_val - 4.0) < 1e-9, f"Mermin-3 ideal={m_val} != 4.0"
        # M0_02 Checkerboard & non-palindromic asymmetric bit-order tagger (v1.2)
        p = _simulate_ideal_cqasm(by_id["M0_02_checkerboard_bitorder_crosstalk"].cqasm)
        assert all((p[i] > 1 - 1e-9) == (i in set(BIPARTITE_A)) for i in range(9))
        assert all((p[9 + i] > 1 - 1e-9) == (i in {0, 1, 4, 8}) for i in range(9))

        # Exact two-qubit pair-parity helper for M5_05 Bell lower-bound verification
        def _sim_pair_parity(cqasm_str: str, b0: int, b1: int, sz_sign: int = +1) -> float:
            # Exact segment statevector parity <Z_b0 Z_b1> on the arm containing (b0, b1)
            I2 = np.eye(2, dtype=np.complex128)
            X2 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
            Y2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
            Z2 = np.array([[1, 0], [0, -1]], dtype=np.complex128)
            def rx(th): return math.cos(th/2)*I2 - 1j*math.sin(th/2)*X2
            def ry(th): return math.cos(th/2)*I2 - 1j*math.sin(th/2)*Y2
            def rz(th):
                t = sz_sign * th
                return np.array([[np.exp(-0.5j*t), 0], [0, np.exp(0.5j*t)]], dtype=np.complex128)
            st = np.zeros(1 << NUM_QUBITS, dtype=np.complex128); st[0] = 1.0
            meas_map: Dict[int, int] = {}
            reset_cnt = 0
            for raw in cqasm_str.splitlines():
                ln = raw.strip()
                if not ln or ln.startswith(("//", "version", "qubit", "bit", "barrier", "wait(")):
                    continue
                if ln.startswith("reset "):
                    reset_cnt += 1
                    if reset_cnt == NUM_QUBITS:
                        if b0 in meas_map and b1 in meas_map:
                            break
                        st = np.zeros(1 << NUM_QUBITS, dtype=np.complex128); st[0] = 1.0
                        meas_map.clear(); reset_cnt = 0
                    continue
                mm = re.match(r"^b\[(\d+)\]\s*=\s*measure\s+q\[(\d+)\]$", ln)
                if mm:
                    meas_map[int(mm.group(1))] = int(mm.group(2))
                    continue
                mc = re.match(r"^CZ\s+q\[(\d+)\]\s*,\s*q\[(\d+)\]$", ln)
                if mc:
                    a, b = int(mc.group(1)), int(mc.group(2))
                    s = st.reshape([2]*NUM_QUBITS); idx = [slice(None)]*NUM_QUBITS; idx[a]=1; idx[b]=1; s[tuple(idx)] *= -1
                    st = s.reshape(-1); continue
                mr = re.match(r"^R([xyz])\(([^)]+)\)\s+q\[(\d+)\]$", ln)
                if mr:
                    ax, ang, q = mr.group(1), float(mr.group(2)), int(mr.group(3))
                    U = rx(ang) if ax=="x" else (ry(ang) if ax=="y" else rz(ang))
                    s = st.reshape([2]*NUM_QUBITS); st = np.moveaxis(np.tensordot(U, s, axes=([1],[q])), 0, q).reshape(-1); continue
                m1 = re.match(r"^(X|Y|Z|S|Sdag|X90|mX90|Y90|mY90)\s+q\[(\d+)\]$", ln)
                if m1:
                    g, q = m1.group(1), int(m1.group(2))
                    gm = {"X":X2,"Y":Y2,"Z":Z2,"S":rz(math.pi/2),"Sdag":rz(-math.pi/2),"X90":rx(math.pi/2),"mX90":rx(-math.pi/2),"Y90":ry(math.pi/2),"mY90":ry(-math.pi/2)}
                    s = st.reshape([2]*NUM_QUBITS); st = np.moveaxis(np.tensordot(gm[g], s, axes=([1],[q])), 0, q).reshape(-1); continue
            qa, qb = meas_map[b0], meas_map[b1]
            probs = np.abs(st) ** 2
            exp = 0.0
            for bits_int, pr in enumerate(probs):
                if pr < 1e-12: continue
                pa = (bits_int >> (NUM_QUBITS - 1 - qa)) & 1
                pb = (bits_int >> (NUM_QUBITS - 1 - qb)) & 1
                exp += (1.0 if pa == pb else -1.0) * pr
            return float(exp)

        # M5_05 Unpooled native Bell fidelity lower bound: XX = +1, ZZ = +1 -> F_LB = 1.000
        cq_b5 = by_id["M5_05_bell_F_lower_bound_isolated"].cqasm
        for pi in range(3):
            xx_b = _sim_pair_parity(cq_b5, 2 * pi, 2 * pi + 1, +1)
            zz_b = _sim_pair_parity(cq_b5, 6 + 2 * pi, 6 + 2 * pi + 1, +1)
            assert abs(0.5 * (xx_b + zz_b) - 1.0) < 1e-9, f"M5_05 Bell F_LB != 1: {xx_b}, {zz_b}"

        # M5_04 Linear 1Q pulse-area ladder exact arcsin unit test (eps_true = +0.015)
        # Exact identity: P1(4k+1) - P1(4k+3) = sin((4k+2)*pi*eps/2) * cos(pi*eps/2)
        eps_true = 0.015
        X2_t = np.array([[0, 1], [1, 0]], dtype=np.complex128)
        th_t = (math.pi / 2.0) * (1.0 + eps_true)
        Gp_t = math.cos(th_t / 2.0) * np.eye(2) - 1j * math.sin(th_t / 2.0) * X2_t
        dks_t, mids_t = [], []
        for na, nb in ((1, 3), (9, 11), (17, 19)):
            pa_t = float(abs((np.linalg.matrix_power(Gp_t, na) @ np.array([1, 0]))[1]) ** 2)
            pb_t = float(abs((np.linalg.matrix_power(Gp_t, nb) @ np.array([1, 0]))[1]) ** 2)
            dks_t.append(pa_t - pb_t)
            mids_t.append(0.5 * (na + nb))
        eps_rec = 0.0
        for _ in range(4):
            c_fac = max(math.cos(0.5 * math.pi * eps_rec), 1e-6)
            angs_t = [math.asin(max(-0.999999, min(0.999999, dk / c_fac))) for dk in dks_t]
            eps_rec = (2.0 / math.pi) * sum(m * a for m, a in zip(mids_t, angs_t)) / sum(m * m for m in mids_t)
        assert abs(eps_rec - eps_true) < 1e-12, f"M5_04 linear ladder recovery error: {eps_rec} != {eps_true}"

        # M5_10 4xCZ complex (X,Y|b) phase demodulator exact unit test (delta_CZ = +4.5 deg, phi_a = -3.0 deg)
        I2_t = np.eye(2, dtype=np.complex128)
        Y2_t = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
        def _ry_t(a): return math.cos(a/2)*I2_t - 1j*math.sin(a/2)*Y2_t
        def _rx_t(a): return math.cos(a/2)*I2_t - 1j*math.sin(a/2)*X2_t
        dcz_t, pa_t = math.radians(4.5), math.radians(-3.0)
        Ucz_t = np.diag([1.0, 1.0, np.exp(1j * pa_t), -np.exp(1j * (pa_t + dcz_t))])
        psi_cz = np.linalg.matrix_power(Ucz_t, 4) @ np.kron(_ry_t(math.pi/2), _ry_t(math.pi/2)) @ np.array([1,0,0,0], dtype=np.complex128)
        px_cz = np.abs(np.kron(_ry_t(-math.pi/2), I2_t) @ psi_cz) ** 2
        py_cz = np.abs(np.kron(_rx_t(+math.pi/2), I2_t) @ psi_cz) ** 2
        x0_c = (px_cz[0] - px_cz[2]) / (px_cz[0] + px_cz[2])
        x1_c = (px_cz[1] - px_cz[3]) / (px_cz[1] + px_cz[3])
        y0_c = (py_cz[0] - py_cz[2]) / (py_cz[0] + py_cz[2])
        y1_c = (py_cz[1] - py_cz[3]) / (py_cz[1] + py_cz[3])
        z0_c, z1_c = x0_c + 1j * y0_c, x1_c + 1j * y1_c
        d_rec = math.degrees(math.atan2((z1_c * z0_c.conjugate()).imag, (z1_c * z0_c.conjugate()).real)) / 4.0
        p_rec = math.degrees(math.atan2(z0_c.imag, z0_c.real)) / 4.0
        assert abs(d_rec - 4.5) < 1e-9 and abs(p_rec - (-3.0)) < 1e-9, f"M5_10 demod error: {d_rec}, {p_rec}"

        print("[SELFTEST] PASS 3/4: Exact 9-qubit statevector & demodulator verification (M0+Chk, M1 RH/LH, M4, M5 Mirror/Two-Mirror/Bell F=1/1Q-Linear/4xCZ-Demod, M6, M8 Mermin=4.000)")
    except ImportError:
        print("[SELFTEST] SKIP 3/4: numpy not installed (statevector verification skipped)")

    # 4. Synthetic analyzer round-trip check (both quick and full!)
    synth_q = _make_synthetic_results(quick)
    rep_q = analyze_results(quick, synth_q)
    synth_f = _make_synthetic_results(full)
    rep_f = analyze_results(full, synth_f)
    assert rep_q["summary"]["modules_evaluated"] == 9
    assert rep_f["summary"]["modules_evaluated"] == 9
    assert len(rep_f["modules"]["M7_mcm_comeas"]["directed_24_edges_pp"]) == 24
    print(f"[SELFTEST] PASS 4/4: Analyzer self-test OK (quick={rep_q['summary']['overall_status']}, "
          f"full={rep_f['summary']['overall_status']}, 24/24 MCM edges & Span-1/Span-2 decoded)")
    return 0


# =============================================================================
# 4. Automated Offline Analyzer (Quantum Inspire Lossless Histograms -> Report)
# =============================================================================

def _bit_val(bitstring: str, bit_index: int, bit_order: str = "msb") -> int:
    """
    Extract bit b[bit_index] from a Quantum Inspire bitstring.
    QI cQASM 3.0 default returns MSB-first strings where b[0] is the RIGHTMOST character (`bitstring[-1 - bit_index]`).
    Use bit_order='lsb' if caller stores b[0] at index 0.
    """
    return int(bitstring[-1 - bit_index]) if bit_order == "msb" else int(bitstring[bit_index])


def _marginal_p1(counts: Dict[str, int], bit_index: int, bit_order: str = "msb") -> float:
    tot = sum(counts.values())
    if tot == 0:
        return float("nan")
    ones = sum(v for k, v in counts.items() if _bit_val(k, bit_index, bit_order) == 1)
    return ones / tot


def _joint_prob(counts: Dict[str, int], specs: Dict[int, int], bit_order: str = "msb") -> float:
    tot = sum(counts.values())
    if tot == 0:
        return float("nan")
    hit = sum(v for k, v in counts.items() if all(_bit_val(k, bi, bit_order) == val for bi, val in specs.items()))
    return hit / tot


def _corr_lag1(counts: Dict[str, int], b_prev: int, b_curr: int, bit_order: str = "msb") -> float:
    p1 = _marginal_p1(counts, b_prev, bit_order)
    p2 = _marginal_p1(counts, b_curr, bit_order)
    p11 = _joint_prob(counts, {b_prev: 1, b_curr: 1}, bit_order)
    denom = math.sqrt(max(p1 * (1 - p1) * p2 * (1 - p2), 1e-15))
    return (p11 - p1 * p2) / denom


def _parity_exp(counts: Dict[str, int], bits: Sequence[int], bit_order: str = "msb") -> float:
    tot = sum(counts.values())
    if tot == 0:
        return float("nan")
    acc = 0.0
    for k, v in counts.items():
        par = 1
        for bi in bits:
            if _bit_val(k, bi, bit_order) == 1:
                par *= -1
        acc += par * v
    return acc / tot


def _teff_mk(p1: float, freq_ghz: float = DEFAULT_FREQ_GHZ) -> Optional[float]:
    """Convert equilibrium |1> population into upper-bound effective temperature (mK)."""
    if p1 <= 1e-6 or p1 >= 0.5:
        return None
    # h * f / k_B = 47.99243 mK / GHz
    return (47.99243 * freq_ghz) / math.log((1.0 - p1) / p1)


def analyze_results(
    jobs: Sequence[DiagnosticJob],
    results_map: Dict[str, Dict[str, int]],
    bit_order: str = "msb",
    freq_ghz: float = DEFAULT_FREQ_GHZ,
) -> Dict[str, Any]:
    """
    Produce a structured hardware health card across M0–M8 from raw lossless bitstring histograms.
    results_map: { job_id: { "0101...": count, ... } }
    """
    out: Dict[str, Any] = {
        "schema": "TUNA9-XRAY-REPORT-v1.0",
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "bit_order": bit_order,
        "modules": {},
        "flags": [],
    }
    by_id = {j.job_id: j for j in jobs}

    # --- M0: SPAM, Latch & Start/End Drift ---
    m0: Dict[str, Any] = {}
    for tag in ("START", "END"):
        jid = f"M0_{tag}_spam_latch_bracket"
        if jid in results_map:
            c = results_map[jid]
            p0 = [_marginal_p1(c, i, bit_order) for i in range(9)]
            p1 = [_marginal_p1(c, 9 + i, bit_order) for i in range(9)]
            ro_fid = [0.5 * ((1 - p0[i]) + p1[i]) for i in range(9)]
            latched = [i for i in range(9) if (p0[i] > 0.95 and p1[i] > 0.95) or (p0[i] < 0.05 and p1[i] < 0.05)]
            m0[tag] = {"e01": p0, "p1_given_1": p1, "ro_fidelity": ro_fid, "latched_qubits": latched}
            if latched:
                out["flags"].append(f"CRITICAL [M0-{tag}]: Hard readout latch detected on qubits {latched} (DEAD-95/111)")
    if "START" in m0 and "END" in m0:
        drift_pp = [100.0 * (m0["END"]["ro_fidelity"][i] - m0["START"]["ro_fidelity"][i]) for i in range(9)]
        m0["end_minus_start_ro_pp"] = drift_pp
        drifted = [i for i, d in enumerate(drift_pp) if abs(d) > 3.0]
        if drifted:
            out["flags"].append(f"WARN [M0]: |END-START| RO fidelity shift >3 pp on qubits {drifted} (DEAD-161)")
    if "M0_02_checkerboard_bitorder_crosstalk" in results_map:
        c = results_map["M0_02_checkerboard_bitorder_crosstalk"]
        pA = [_marginal_p1(c, i, bit_order) for i in range(9)]
        pB = [_marginal_p1(c, 9 + i, bit_order) for i in range(9)]
        chk_e01 = sum(pA[q] for q in BIPARTITE_B) / len(BIPARTITE_B)
        chk_e10 = sum(1.0 - pA[q] for q in BIPARTITE_A) / len(BIPARTITE_A)
        tag_expected = [1 if i in (0, 1, 4, 8) else 0 for i in range(9)]
        tag_match = all((pB[i] > 0.5) == bool(tag_expected[i]) for i in range(9))
        chk_info: Dict[str, Any] = {
            "checkerboard_e01": round(chk_e01, 4),
            "checkerboard_e10": round(chk_e10, 4),
            "bit_order_tag_p1": [round(x, 4) for x in pB],
            "bit_order_tag_match": tag_match,
        }
        if "START" in m0:
            u_e01 = sum(m0["START"]["e01"][q] for q in BIPARTITE_B) / len(BIPARTITE_B)
            u_e10 = sum(1.0 - m0["START"]["p1_given_1"][q] for q in BIPARTITE_A) / len(BIPARTITE_A)
            chk_info["checkerboard_e01_excess_pp"] = round(100.0 * (chk_e01 - u_e01), 3)
            chk_info["checkerboard_e10_excess_pp"] = round(100.0 * (chk_e10 - u_e10), 3)
            if abs(chk_info["checkerboard_e01_excess_pp"]) > 2.0 or abs(chk_info["checkerboard_e10_excess_pp"]) > 2.0:
                out["flags"].append(f"WARN [M0]: Simultaneous readout assignment crosstalk >2 pp (e01={chk_info['checkerboard_e01_excess_pp']:+.2f} pp, e10={chk_info['checkerboard_e10_excess_pp']:+.2f} pp)")
        if not tag_match:
            out["flags"].append("CRITICAL [M0]: Asymmetric bit-order verifier mismatch (MSB/LSB or qubit permutation error)")
        m0["checkerboard_bitorder"] = chk_info
    if m0:
        out["modules"]["M0_spam_latch"] = m0

    # --- M1: Orientation Parity & Reset ---
    m1: Dict[str, Any] = {}
    if "M1_01_parity_param_all9" in results_map:
        c = results_map["M1_01_parity_param_all9"]
        pA = [_marginal_p1(c, i, bit_order) for i in range(9)]
        pB = [_marginal_p1(c, 9 + i, bit_order) for i in range(9)]
        parity_sign = [(-1 if (pA[i] > 0.5 and pB[i] < 0.5) else (+1 if (pA[i] < 0.5 and pB[i] > 0.5) else 0)) for i in range(9)]
        m1["param_parity_sign"] = parity_sign
        m1["pA_pos90"] = pA
        m1["pB_neg90"] = pB
        if any(s == -1 for s in parity_sign):
            out["flags"].append(f"INFO [M1]: Odd 3-axis 1Q parity (s_X s_Y s_Z = -1) on qubits {[i for i, s in enumerate(parity_sign) if s == -1]} (DEAD-60/97)")
    if "M1_03_within_shot_reset_all9" in results_map:
        c = results_map["M1_03_within_shot_reset_all9"]
        m1["reset_pre_p1"] = [_marginal_p1(c, i, bit_order) for i in range(9)]
        m1["reset_residual_p1"] = [_marginal_p1(c, 9 + i, bit_order) for i in range(9)]
    if m1:
        out["modules"]["M1_isa_parity_reset"] = m1

    # --- M2: Effective Temperature & T1 ---
    m2: Dict[str, Any] = {}
    if "START" in m0:
        m2["T_eff_upper_mK"] = [_teff_mk(p, freq_ghz) for p in m0["START"]["e01"]]
    if "M2_01_T1_1us_4us_all9" in results_map:
        c = results_map["M2_01_T1_1us_4us_all9"]
        p1u = [_marginal_p1(c, i, bit_order) for i in range(9)]
        p4u = [_marginal_p1(c, 9 + i, bit_order) for i in range(9)]
        t1_est = []
        intercept_anom = []
        for i in range(9):
            if p1u[i] > p4u[i] > 0.01:
                t1 = 3.0 / math.log(p1u[i] / p4u[i])
                p0_extrap = p1u[i] * math.exp(1.0 / t1)
                t1_est.append(round(t1, 3))
                # Compare extrapolated t=0 against actual M0 START |1>
                if "START" in m0 and (m0["START"]["p1_given_1"][i] - p0_extrap) > 0.10:
                    intercept_anom.append(i)
            else:
                t1_est.append(None)
        m2["T1_us_1_4_fit"] = t1_est
        m2["nonexp_intercept_qubits"] = intercept_anom
        if intercept_anom:
            out["flags"].append(f"WARN [M2]: Non-exponential T1 intercept (>10 pp fast drop) on qubits {intercept_anom} (DEAD-166)")
    if "M2_04_N18_dirty_cooler_vs_passive_reset" in results_map:
        c = results_map["M2_04_N18_dirty_cooler_vs_passive_reset"]
        m2["n18_dirty_cooler"] = {
            "armA_q1_hot_after_2cyc": round(_marginal_p1(c, 0, bit_order), 4),
            "armA_q3_sink": round(_marginal_p1(c, 1, bit_order), 4),
            "armA_q4_spectator_survive": round(_marginal_p1(c, 2, bit_order), 4),
            "armB_q1_after_reset": round(_marginal_p1(c, 3, bit_order), 4),
            "armB_q4_spectator_after_reset": round(_marginal_p1(c, 5, bit_order), 4),
        }
    if m2:
        out["modules"]["M2_temperature_T1"] = m2

    # --- M3: Ramsey Detuning, Hahn Echo & Static ZZ ---
    m3: Dict[str, Any] = {}
    for label in ("SetA", "SetB"):
        j320 = f"M3_01_ramsey320ns_{label}_XY"
        j640 = f"M3_02_ramsey640ns_{label}_XY"
        if j320 in results_map:
            qs = by_id[j320].meta["qubits"]
            c = results_map[j320]
            k = len(qs)
            for idx, q in enumerate(qs):
                mx = 1.0 - 2.0 * _marginal_p1(c, idx, bit_order)
                my = 1.0 - 2.0 * _marginal_p1(c, k + idx, bit_order)
                phi320 = math.atan2(my, mx)
                vis320 = math.hypot(mx, my)
                entry = {"vis_320ns": round(vis320, 4), "phi_320ns_deg": round(math.degrees(phi320), 2),
                         "df_kHz_est": round(phi320 / (2 * math.pi * 0.32e-6) / 1e3, 1)}
                if j640 in results_map:
                    c2 = results_map[j640]
                    mx2 = 1.0 - 2.0 * _marginal_p1(c2, idx, bit_order)
                    my2 = 1.0 - 2.0 * _marginal_p1(c2, k + idx, bit_order)
                    phi640 = math.atan2(my2, mx2)
                    dphi = (phi640 - phi320 + math.pi) % (2 * math.pi) - math.pi
                    entry["df_kHz_unaliased"] = round(dphi / (2 * math.pi * 0.32e-6) / 1e3, 1)
                m3[f"q{q}"] = entry
    if "M3_03_hahn_echo_1p6us_all9" in results_map:
        c = results_map["M3_03_hahn_echo_1p6us_all9"]
        m3["hahn_echo_1p6us_ret"] = {
            **{f"q{q}": round(1.0 - _marginal_p1(c, q, bit_order), 4) for q in BIPARTITE_A},
            **{f"q{q}": round(1.0 - _marginal_p1(c, 9 + q, bit_order), 4) for q in BIPARTITE_B},
        }
    if "M3_04_static_ZZ_setA_vs_setB1" in results_map:
        c = results_map["M3_04_static_ZZ_setA_vs_setB1"]
        qs = list(BIPARTITE_A)
        k = len(qs)
        m3["static_ZZ_delta_my_setA"] = {
            f"q{q}": round((1 - 2 * _marginal_p1(c, k + i, bit_order)) - (1 - 2 * _marginal_p1(c, i, bit_order)), 4)
            for i, q in enumerate(qs)
        }
    if m3:
        out["modules"]["M3_ramsey_detuning"] = m3

    # --- M4: Plasmon / |2> Leakage Screen ---
    m4: Dict[str, Any] = {"caveat": "Binary delta_IX is a screening witness (blind at r_2=0.5 & confounded with contextual X error per DEAD-73/145); confirm hits with 3-state IQ."}
    idle_dix = None
    if "M4_02_plasmon_idle640ns_control_deltaIX_all9" in results_map:
        c = results_map["M4_02_plasmon_idle640ns_control_deltaIX_all9"]
        idle_dix = [_marginal_p1(c, i, bit_order) + _marginal_p1(c, 9 + i, bit_order) - 1.0 for i in range(9)]
        m4["idle_640ns_delta_IX"] = [round(x, 4) for x in idle_dix]
    if "M4_01_plasmon_1Q_DRAG_stress_deltaIX_all9" in results_map:
        c = results_map["M4_01_plasmon_1Q_DRAG_stress_deltaIX_all9"]
        s1q = [_marginal_p1(c, i, bit_order) + _marginal_p1(c, 9 + i, bit_order) - 1.0 for i in range(9)]
        m4["stress_1Q_delta_IX"] = [round(x, 4) for x in s1q]
        if idle_dix:
            m4["excess_1Q_delta_IX_pp"] = [round(100 * (s1q[i] - idle_dix[i]), 2) for i in range(9)]
    for j in jobs:
        if j.module == "M4" and j.meta.get("probe") == "plasmon_2q_10cz" and j.job_id in results_map:
            c = results_map[j.job_id]
            mq = j.meta["meas_qubits"]
            k = len(mq)
            edge_res = {}
            for ei, (u, v) in enumerate(j.meta["edges"]):
                p1_u = _marginal_p1(c, 2 * ei, bit_order)
                p1_u_x = _marginal_p1(c, k + 2 * ei, bit_order)
                dix_u = p1_u + p1_u_x - 1.0
                edge_res[f"({u},{v})"] = {"P_u_survive": round(p1_u, 4), "delta_IX_u": round(dix_u, 4)}
                if p1_u < 0.75:
                    out["flags"].append(f"WARN [M4]: High 10xCZ |10> loss on edge ({u},{v}): P(q[{u}]=1)={p1_u:.3f}")
            m4[j.job_id] = edge_res
    if len(m4) > 1:
        out["modules"]["M4_plasmon_leakage"] = m4

    # --- M5: Reflections I (Mirror RB + Pairwise Covariances, Two-Mirror Walsh, Linear 1Q Amp, Bell F_LB, 4xCZ Demod) ---
    m5: Dict[str, Any] = {}
    if "M5_01_mirror_rb_6Q_parallel_D2_D4" in results_map:
        c = results_map["M5_01_mirror_rb_6Q_parallel_D2_D4"]
        n_tot_m5 = max(sum(c.values()), 1)
        p_joint_d2 = _joint_prob(c, {i: 0 for i in range(6)}, bit_order)
        p_joint_d4 = _joint_prob(c, {6 + i: 0 for i in range(6)}, bit_order)
        p_s = [_joint_prob(c, {6 + 2 * pi: 0, 6 + 2 * pi + 1: 0}, bit_order) for pi in range(3)]
        prod_d4 = p_s[0] * p_s[1] * p_s[2]
        # FM6-ported all-pairwise shot-level covariances Cov(S_i, S_j) + exact 8-cell delta-method CI on log R
        pair_covs: Dict[str, float] = {}
        for i in range(3):
            for j in range(i + 1, 3):
                pij = _joint_prob(c, {6 + 2 * i: 0, 6 + 2 * i + 1: 0, 6 + 2 * j: 0, 6 + 2 * j + 1: 0}, bit_order)
                pair_covs[f"cov_p{i}_p{j}"] = round(pij - p_s[i] * p_s[j], 5)
        cell_p = [0.0] * 8
        for bs, cnt in c.items():
            s0 = 1 if (_bit_val(bs, 6, bit_order) == 0 and _bit_val(bs, 7, bit_order) == 0) else 0
            s1 = 1 if (_bit_val(bs, 8, bit_order) == 0 and _bit_val(bs, 9, bit_order) == 0) else 0
            s2 = 1 if (_bit_val(bs, 10, bit_order) == 0 and _bit_val(bs, 11, bit_order) == 0) else 0
            cell_p[s0 | (s1 << 1) | (s2 << 2)] += cnt / n_tot_m5
        ratio_d4 = p_joint_d4 / max(prod_d4, 1e-12)
        log_r = math.log(max(ratio_d4, 1e-12))
        if p_joint_d4 > 1e-9 and all(x > 1e-9 for x in p_s):
            grads = []
            for code in range(8):
                g = (1.0 / p_joint_d4 if code == 7 else 0.0)
                for k in range(3):
                    if (code >> k) & 1:
                        g -= 1.0 / p_s[k]
                grads.append(g)
            eg = sum(cell_p[code] * grads[code] for code in range(8))
            eg2 = sum(cell_p[code] * (grads[code] ** 2) for code in range(8))
            se_log_r = math.sqrt(max((eg2 - eg * eg) / n_tot_m5, 0.0))
        else:
            se_log_r = 0.0
        m5["mirror_6Q_D2_joint"] = round(p_joint_d2, 4)
        m5["mirror_6Q_D4_joint"] = round(p_joint_d4, 4)
        m5["mirror_6Q_D4_indep_prod"] = round(prod_d4, 4)
        m5["mirror_6Q_D4_crosstalk_gap_pp"] = round(100.0 * (p_joint_d4 - prod_d4), 2)
        m5["mirror_6Q_D4_R"] = round(ratio_d4, 4)
        m5["mirror_6Q_D4_log_R"] = round(log_r, 5)
        m5["mirror_6Q_D4_log_R_CI95"] = [round(log_r - 1.96 * se_log_r, 5), round(log_r + 1.96 * se_log_r, 5)]
        m5["mirror_6Q_D4_pairwise_covs"] = pair_covs
    if "M5_03_two_mirror_KI_KZ_bell_walsh_6Q" in results_map:
        c = results_map["M5_03_two_mirror_KI_KZ_bell_walsh_6Q"]
        pair_pauli = {}
        for pi, pair in enumerate(ISOLATED_PAIRS):
            pa, pb = 2 * pi, 2 * pi + 1
            ki = {lbl: round(_joint_prob(c, {pa: ba, pb: bb}, bit_order), 4)
                  for lbl, (ba, bb) in (("I", (0, 0)), ("X", (0, 1)), ("Z", (1, 0)), ("Y", (1, 1)))}
            kz = {lbl: round(_joint_prob(c, {6 + pa: ba, 6 + pb: bb}, bit_order), 4)
                  for lbl, (ba, bb) in (("I", (0, 0)), ("X", (0, 1)), ("Z", (1, 0)), ("Y", (1, 1)))}
            pair_pauli[f"{pair}"] = {"K_I": ki, "K_Z_echo": kz, "coherent_Z_pp": round(100 * (ki["Z"] - kz["Z"]), 2)}
        m5["two_mirror_bell_walsh"] = pair_pauli

    # M5_04a/b/c: Signed linear 1Q pulse-area ladder across all 9Q (FM4-ported)
    lin_jobs = [
        (jid, by_id[jid].meta["n_mid"])
        for jid in ("M5_04a_linear_1Q_amp_n1_n3_all9", "M5_04b_linear_1Q_amp_n9_n11_all9", "M5_04c_linear_1Q_amp_n17_n19_all9")
        if jid in results_map and jid in by_id
    ]
    if lin_jobs:
        eps_pct_all9: List[float] = []
        for q in range(NUM_QUBITS):
            a_spam = 1.0
            if "START" in m0:
                a_cand = m0["START"]["p1_given_1"][q] - m0["START"]["e01"][q]
                if a_cand > 0.2:
                    a_spam = a_cand
            dks_q: List[Tuple[float, float]] = []
            for jid, n_mid in lin_jobs:
                c = results_map[jid]
                dk = (_marginal_p1(c, q, bit_order) - _marginal_p1(c, 9 + q, bit_order)) / a_spam
                dks_q.append((n_mid, dk))
            # Exact inversion of dk = sin(n_mid * pi * eps / 2) * cos(pi * eps / 2)
            eps_q = 0.0
            den = sum(nm * nm for nm, _ in dks_q)
            for _ in range(4):
                c_fac = max(math.cos(0.5 * math.pi * eps_q), 1e-6)
                num = sum(nm * math.asin(max(-0.9999, min(0.9999, dk / c_fac))) for nm, dk in dks_q)
                eps_q = (2.0 / math.pi) * (num / max(den, 1e-12))
            eps_pct_all9.append(round(100.0 * eps_q, 3))
        m5["linear_1Q_overrot_eps_pct"] = eps_pct_all9
        bad_amp = [q for q, ep in enumerate(eps_pct_all9) if abs(ep) > 3.0]
        if bad_amp:
            out["flags"].append(f"WARN [M5]: |1Q pulse-area error| >3% on qubits {bad_amp}: {[eps_pct_all9[q] for q in bad_amp]}")

    # M5_05..09: Unpooled per-edge native Bell fidelity lower bound F >= (XX + ZZ)/2 (FM2-ported)
    bell_lb_edges: Dict[str, Any] = {}
    for j in jobs:
        if j.module == "M5" and j.meta.get("probe") == "bell_F_lb" and j.job_id in results_map:
            c = results_map[j.job_id]
            k = len(j.meta["meas_qubits"])
            for pi, (a, b) in enumerate(j.meta["pairs"]):
                xx = _parity_exp(c, [2 * pi, 2 * pi + 1], bit_order)
                zz = _parity_exp(c, [k + 2 * pi, k + 2 * pi + 1], bit_order)
                f_lb = 0.5 * (xx + zz)
                bell_lb_edges[f"({a},{b})"] = {"XX": round(xx, 4), "ZZ": round(zz, 4), "F_PhiPlus_LB": round(f_lb, 4)}
    if bell_lb_edges:
        vals = [v["F_PhiPlus_LB"] for v in bell_lb_edges.values()]
        m5["bell_F_lower_bounds"] = {
            "per_edge": bell_lb_edges,
            "mean_F_LB": round(sum(vals) / len(vals), 4),
            "min_F_LB": round(min(vals), 4),
            "max_F_LB": round(max(vals), 4),
            "spatial_spread_pp": round(100.0 * (max(vals) - min(vals)), 2),
        }

    # M5_10..13: Complex (X,Y|b) 4xCZ conditional-phase & Stark-phase demodulator (FM5-ported)
    cz_phase_edges: Dict[str, Any] = {}
    for j in jobs:
        if j.module == "M5" and j.meta.get("probe") == "cz_quad_phase" and j.job_id in results_map:
            c = results_map[j.job_id]
            k = len(j.meta["meas_qubits"])
            m_cz = int(j.meta["m_cz"])
            for ei, (a, b) in enumerate(j.meta["edges"]):
                def _cond_a(ba: int, bb: int, bval: int) -> Tuple[float, float]:
                    p0 = _joint_prob(c, {ba: 0, bb: bval}, bit_order)
                    p1 = _joint_prob(c, {ba: 1, bb: bval}, bit_order)
                    pb = p0 + p1
                    return ((p0 - p1) / pb if pb > 1e-12 else 0.0), pb
                x0, pb0x = _cond_a(2 * ei, 2 * ei + 1, 0)
                x1, pb1x = _cond_a(2 * ei, 2 * ei + 1, 1)
                y0, _ = _cond_a(k + 2 * ei, k + 2 * ei + 1, 0)
                y1, _ = _cond_a(k + 2 * ei, k + 2 * ei + 1, 1)
                z0, z1 = complex(x0, y0), complex(x1, y1)
                prod_z = z1 * z0.conjugate()
                d_cz_deg = math.degrees(math.atan2(prod_z.imag, prod_z.real)) / m_cz
                phi_loc_deg = math.degrees(math.atan2(z0.imag, z0.real)) / m_cz
                c0, c1 = abs(z0), abs(z1)
                cz_phase_edges[f"({a},{b})"] = {
                    "delta_CZ_deg": round(d_cz_deg, 3),
                    "phi_local_deg": round(phi_loc_deg, 3),
                    "vis_b0": round(c0, 4),
                    "vis_b1": round(c1, 4),
                    "P_b1": round(pb1x, 4),
                }
                if min(c0, c1) > 0.30 and abs(d_cz_deg) > 5.0:
                    out["flags"].append(f"WARN [M5]: High CZ conditional-phase error on ({a},{b}): delta_CZ = {d_cz_deg:+.2f} deg/CZ")
    if cz_phase_edges:
        m5["cz_quad_phase_demod"] = cz_phase_edges
    if m5:
        out["modules"]["M5_reflections_mirrors"] = m5

    # --- M6: Reflections II (Lag-1 Thermometer, Coupler Reload, Flux Tail, DD) ---
    m6: Dict[str, Any] = {}
    if "M6_01_resetless_K8_lag1_thermometer_q4_q5" in results_map:
        c = results_map["M6_01_resetless_K8_lag1_thermometer_q4_q5"]
        c_q4 = [_corr_lag1(c, k, k + 1, bit_order) for k in range(7)]
        c_q5 = [_corr_lag1(c, 8 + k, 8 + k + 1, bit_order) for k in range(7)]
        m6["lag1_corr_q4_mean"] = round(sum(c_q4) / len(c_q4), 4)
        m6["lag1_corr_q5_mean"] = round(sum(c_q5) / len(c_q5), 4)
        m6["lag1_corr_q5_slope"] = round(c_q5[-1] - c_q5[0], 4)
        if m6["lag1_corr_q5_mean"] > 0.04:
            out["flags"].append(f"WARN [M6]: Elevated reset-less lag-1 memory creep on q[5] ({m6['lag1_corr_q5_mean']:.3f}, DEAD-74)")
    if "M6_02_coupler_CZ14_reload_AB" in results_map and "M6_03_coupler_CZ14_reload_BA" in results_map:
        cab = results_map["M6_02_coupler_CZ14_reload_AB"]
        cba = results_map["M6_03_coupler_CZ14_reload_BA"]
        ctrl_ab = _joint_prob(cab, {0: 0, 1: 1}, bit_order)
        rel_ab = _joint_prob(cab, {2: 0, 3: 1}, bit_order)
        rel_ba = _joint_prob(cba, {0: 0, 1: 1}, bit_order)
        ctrl_ba = _joint_prob(cba, {2: 0, 3: 1}, bit_order)
        delta_ab = 100.0 * (rel_ab - ctrl_ab)
        delta_ba = 100.0 * (rel_ba - ctrl_ba)
        mean_delta = 0.5 * (delta_ab + delta_ba)
        order_asym = abs(delta_ab - delta_ba)
        m6["cz14_reload_delta_P01_pp"] = round(mean_delta, 3)
        m6["cz14_reload_AB_BA_order_asym_pp"] = round(order_asym, 3)
        if mean_delta > 2.0:
            out["flags"].append(f"ALERT [M6]: Active c_{{1,4}} reload transfer ΔP_01 = +{mean_delta:.2f} pp (AK1 signature)")
        if order_asym > 2.0:
            out["flags"].append(f"WARN [M6]: Within-shot AB/BA flux-tail order asymmetry = {order_asym:.2f} pp (DEAD-165)")
    if "M6_04_coupler_CZ14_decay_300ns_vs_3us" in results_map:
        c = results_map["M6_04_coupler_CZ14_decay_300ns_vs_3us"]
        m6["cz14_reload_P01_300ns_pct"] = round(100.0 * _joint_prob(c, {0: 0, 1: 1}, bit_order), 3)
        m6["cz14_reload_P01_3000ns_pct"] = round(100.0 * _joint_prob(c, {2: 0, 3: 1}, bit_order), 3)
    if "M6_05_CZ14_hadamard_I_vs_Z1" in results_map and "M6_06_CZ14_hadamard_Z4_vs_Z1Z4" in results_map:
        c1, c2 = results_map["M6_05_CZ14_hadamard_I_vs_Z1"], results_map["M6_06_CZ14_hadamard_Z4_vs_Z1Z4"]
        # P(00) = coupler occupation proxy, P(01) = direct q1-q4 exchange proxy across {I, Z1, Z4, Z1Z4}
        p00 = [_joint_prob(c1, {0: 0, 1: 0}, bit_order), _joint_prob(c1, {2: 0, 3: 0}, bit_order),
               _joint_prob(c2, {0: 0, 1: 0}, bit_order), _joint_prob(c2, {2: 0, 3: 0}, bit_order)]
        p01 = [_joint_prob(c1, {0: 0, 1: 1}, bit_order), _joint_prob(c1, {2: 0, 3: 1}, bit_order),
               _joint_prob(c2, {0: 0, 1: 1}, bit_order), _joint_prob(c2, {2: 0, 3: 1}, bit_order)]
        m6["cz14_hadamard_coupler_P00_contrast_pp"] = round(25.0 * (p00[0] - p00[1] + p00[2] - p00[3]), 3)
        m6["cz14_hadamard_exchange_P01_contrast_pp"] = round(25.0 * (p01[0] - p01[1] - p01[2] + p01[3]), 3)
    if "M6_07_DD_XY8_vs_XX8_4us" in results_map:
        c = results_map["M6_07_DD_XY8_vs_XX8_4us"]
        qs = by_id["M6_07_DD_XY8_vs_XX8_4us"].meta["qubits"]
        m6["dd_xy8_minus_xx8_pp"] = {
            f"q{q}": round(100.0 * ((1 - _marginal_p1(c, i, bit_order)) - (1 - _marginal_p1(c, len(qs) + i, bit_order))), 2)
            for i, q in enumerate(qs)
        }
    if m6:
        out["modules"]["M6_reflections_tails_memory"] = m6

    # --- M7: MCM Backaction (24 directed edges), AK4 Triple-Bit Collapse, AN1B, X-MCM-X & Mid-MCM Echo ---
    m7: Dict[str, Any] = {}
    dir_edges: Dict[str, float] = {}
    for j in jobs:
        if j.module == "M7" and j.meta.get("probe") == "mcm_directed_map" and j.job_id in results_map:
            c = results_map[j.job_id]
            targets, specs, k_arm = j.meta["targets"], j.meta["spectators"], j.meta["k_arm"]
            for si, sq in enumerate(specs):
                adj = [t for t in targets if (min(sq, t), max(sq, t)) in NATIVE_EDGE_SET]
                t = adj[0]
                ti = targets.index(t)
                # Combined target lift + individual spectator conditional drop P(sq=1|t=1) - P(sq=1|t=0)
                p_t_0 = _marginal_p1(c, ti, bit_order)
                p_t_1 = _marginal_p1(c, k_arm + ti, bit_order)
                lift_pp = round(100.0 * (p_t_1 - p_t_0), 3)
                sq_bit = k_arm + len(targets) + si
                p_sq_and_t1 = _joint_prob(c, {k_arm + ti: 1, sq_bit: 1}, bit_order)
                p_sq_and_t0 = _joint_prob(c, {k_arm + ti: 0, sq_bit: 1}, bit_order)
                cond_drop_pp = None
                if p_t_1 > 1e-6 and (1.0 - p_t_1) > 1e-6:
                    cond_drop_pp = round(100.0 * (p_sq_and_t1 / p_t_1 - p_sq_and_t0 / (1.0 - p_t_1)), 2)
                dir_edges[f"{sq}->{t}"] = {"target_lift_pp": lift_pp, "spec_cond_drop_pp": cond_drop_pp}
                if lift_pp > 2.5 and (cond_drop_pp is None or cond_drop_pp < -15.0):
                    out["flags"].append(
                        f"ALERT [M7]: Active MCM transfer edge q[{sq}]->mcm(q[{t}]) (lift=+{lift_pp:.2f} pp, cond_drop={cond_drop_pp} pp)"
                    )
    if dir_edges:
        m7["directed_24_edges_pp"] = dir_edges
    if "M7_08_AK4_comeas_triplebit_q2_q4" in results_map:
        c = results_map["M7_08_AK4_comeas_triplebit_q2_q4"]
        p_q2_a = _marginal_p1(c, 0, bit_order)
        p_q4l_a = _marginal_p1(c, 1, bit_order)
        p_q2_b = _marginal_p1(c, 2, bit_order)
        p_q4l_b = _marginal_p1(c, 4, bit_order)
        p_11 = _joint_prob(c, {2: 1, 3: 1}, bit_order)
        p_110 = _joint_prob(c, {2: 1, 3: 1, 4: 0}, bit_order)
        collapse = (p_110 / p_11) if p_11 > 1e-6 else None
        m7["ak4_comeas_delta_q2_pp"] = round(100.0 * (p_q2_b - p_q2_a), 3)
        m7["ak4_comeas_delta_q4l_pp"] = round(100.0 * (p_q4l_b - p_q4l_a), 3)
        m7["ak4_triplebit_11_to_0_pct"] = round(100.0 * collapse, 2) if collapse is not None else None
        if collapse is not None and collapse > 0.70:
            out["flags"].append(f"ALERT [M7]: AK4 triple-bit collapse P(q4_l=0|1,1) = {100*collapse:.1f}% (mid-window jump)")
    if "M7_09_AN1B_staggered_ro_400ns_q2_q4" in results_map:
        c = results_map["M7_09_AN1B_staggered_ro_400ns_q2_q4"]
        p_q2 = _marginal_p1(c, 0, bit_order)
        p_10 = _joint_prob(c, {0: 1, 1: 0}, bit_order)
        m7["an1b_staggered_400ns_P_q4e0_given_q2e1_pct"] = round(100.0 * p_10 / p_q2, 2) if p_q2 > 1e-6 else None
    if "M7_10_XMCMX_occupancy_blockade_q2_q4" in results_map:
        c = results_map["M7_10_XMCMX_occupancy_blockade_q2_q4"]
        m7["xmcmx_q4_gain_pp"] = round(100.0 * (_marginal_p1(c, 3, bit_order) - _marginal_p1(c, 1, bit_order)), 3)
    if "M7_11_mid_MCM_hahn_echo_rescue_q1_q6" in results_map:
        c = results_map["M7_11_mid_MCM_hahn_echo_rescue_q1_q6"]
        m7["mid_mcm_echo_gain_q1_pp"] = round(100.0 * ((1 - _marginal_p1(c, 4, bit_order)) - (1 - _marginal_p1(c, 1, bit_order))), 2)
        m7["mid_mcm_echo_gain_q6_pp"] = round(100.0 * ((1 - _marginal_p1(c, 5, bit_order)) - (1 - _marginal_p1(c, 2, bit_order))), 2)
    if m7:
        out["modules"]["M7_mcm_comeas"] = m7

    # --- M8: System Integration (Mermin-3, Shadow Sentinel, Packing, Reset-Free QEC Span-1 vs Span-2, Drift) ---
    m8: Dict[str, Any] = {}
    if "M8_01_bit18_3x3_resetless_packing" in results_map:
        c = results_map["M8_01_bit18_3x3_resetless_packing"]
        # Cycle 0 ZZ parity on each of the 3 pairs (should be ~1.0 for |Phi-> Bell states!)
        m8["bit18_cycle0_pair_ZZ"] = {
            f"{pair}": round(_parity_exp(c, [2 * pi, 2 * pi + 1], bit_order), 4)
            for pi, pair in enumerate(ISOLATED_PAIRS)
        }
    if "M8_03_mermin3_XXX_XYY_q146" in results_map and "M8_04_mermin3_YXY_YYX_q146" in results_map:
        c1, c2 = results_map["M8_03_mermin3_XXX_XYY_q146"], results_map["M8_04_mermin3_YXY_YYX_q146"]
        m_val = _parity_exp(c1, [0, 1, 2], bit_order) - _parity_exp(c1, [3, 4, 5], bit_order) \
              - _parity_exp(c2, [0, 1, 2], bit_order) - _parity_exp(c2, [3, 4, 5], bit_order)
        m8["mermin3_raw"] = round(m_val, 4)
        m8["mermin3_beats_2sqrt2"] = bool(m_val > 2.0 * math.sqrt(2.0))
    if "M8_02_shadow_sentinel_q8_vs_q4" in results_map:
        c = results_map["M8_02_shadow_sentinel_q8_vs_q4"]
        m8["sentinel_q8_crosstalk_on_q4_pp"] = round(100.0 * (_marginal_p1(c, 3, bit_order) - _marginal_p1(c, 0, bit_order)), 3)
    # Reset-free R=4 repetition code: compare Span-1 (m_t^m_{t-1}) vs Span-2 (m_t^m_{t-2}) detector fire rates & raw majority!
    qec_res = {}
    for init_lbl, jid in (("000", "M8_05_resetfree_repcode_R4_000"), ("111", "M8_06_resetfree_repcode_R4_111")):
        if jid in results_map:
            c = results_map[jid]
            tot = sum(c.values())
            target_bit = 0 if init_lbl == "000" else 1
            maj_err = 0
            s1_fires, s2_fires = 0, 0
            for bs, cnt in c.items():
                # bits 0..7 = (A0_r0, A1_r0, A0_r1, A1_r1, A0_r2, A1_r2, A0_r3, A1_r3); bits 8..10 = D0, D1, D2
                d_bits = [_bit_val(bs, 8, bit_order), _bit_val(bs, 9, bit_order), _bit_val(bs, 10, bit_order)]
                if (1 if sum(d_bits) >= 2 else 0) != target_bit:
                    maj_err += cnt
                for a_off in (0, 1):
                    ms = [_bit_val(bs, 2 * r + a_off, bit_order) for r in range(4)]
                    # Span-1 detectors (naive): m_r ^ m_{r-1}
                    s1_fires += cnt * sum(ms[r] ^ (ms[r - 1] if r > 0 else 0) for r in range(4))
                    # Span-2 detectors (reset-free exact, DEAD-110): m_r ^ m_{r-2}
                    s2_fires += cnt * sum(ms[r] ^ (ms[r - 2] if r >= 2 else 0) for r in range(4))
            qec_res[init_lbl] = {
                "raw_majority_err_pct": round(100.0 * maj_err / max(tot, 1), 3),
                "span1_detector_rate": round(s1_fires / max(tot * 8, 1), 4),
                "span2_detector_rate": round(s2_fires / max(tot * 8, 1), 4),
            }
    if qec_res:
        m8["resetfree_repcode_R4"] = qec_res
    # Interleaved seismology drift index: sigma_job / sigma_shot across reps 1..3 (DEAD-135/161)
    canary_ids = [f"M8_0{6 + r}_seismology_drift_canary_rep{r}" for r in (1, 2, 3)]
    if all(cid in results_map for cid in canary_ids):
        drift_ratio = {}
        for q in range(NUM_QUBITS):
            ps = [_marginal_p1(results_map[cid], q, bit_order) for cid in canary_ids]
            mean_p = sum(ps) / len(ps)
            sd_job = math.sqrt(sum((x - mean_p) ** 2 for x in ps) / max(len(ps) - 1, 1))
            n_shots = sum(results_map[canary_ids[0]].values())
            sd_shot = math.sqrt(max(mean_p * (1 - mean_p), 1e-6) / max(n_shots, 1))
            ratio = round(sd_job / sd_shot, 2)
            drift_ratio[f"q{q}"] = ratio
            if ratio > 10.0:
                out["flags"].append(f"WARN [M8]: Severe inter-job non-stationarity on q[{q}] (SD_job/SD_shot = {ratio}x, DEAD-135)")
        m8["drift_index_sd_ratio"] = drift_ratio
    if m8:
        out["modules"]["M8_system"] = m8

    n_crit = sum(1 for f in out["flags"] if f.startswith("CRITICAL"))
    n_alert = sum(1 for f in out["flags"] if f.startswith(("ALERT", "WARN")))
    out["summary"] = {
        "modules_evaluated": len(out["modules"]),
        "critical_flags": n_crit,
        "warn_or_alert_flags": n_alert,
        "overall_status": "FAIL" if n_crit > 0 else ("WARN" if n_alert > 0 else "PASS"),
    }
    return out


def _make_synthetic_results(jobs: Sequence[DiagnosticJob]) -> Dict[str, Dict[str, int]]:
    """Minimal synthetic bitstring counts (MSB-first) to verify the analyzer pipeline offline."""
    out: Dict[str, Dict[str, int]] = {}
    for j in jobs:
        n = j.n_bits
        if j.job_id == "M0_02_checkerboard_bitorder_crosstalk":
            # Arm A (b0..8): BIPARTITE_A=(0,3,4,5,8)=1 -> MSB "100111001"; Arm B (b9..17): (0,1,4,8)=1 -> MSB "100010011"
            arm_a = "".join("1" if i in BIPARTITE_A else "0" for i in reversed(range(9)))
            arm_b = "".join("1" if i in (0, 1, 4, 8) else "0" for i in reversed(range(9)))
            out[j.job_id] = {arm_b + arm_a: 16000, "0" * 18: 384}
        elif j.job_id.startswith("M0_"):
            # b0..8 = 0, b9..17 = 1 -> MSB string is "1"*9 + "0"*9
            out[j.job_id] = {"1" * 9 + "0" * 9: 16000, "1" * 9 + "0" * 8 + "1": 384}
        elif j.job_id == "M1_01_parity_param_all9":
            # Left-handed Tuna-9 signature: b0..8 = 1, b9..17 = 0 -> MSB "0"*9 + "1"*9
            out[j.job_id] = {"0" * 9 + "1" * 9: 16000, "0" * 18: 384}
        elif j.meta.get("probe") == "linear_1q_amp":
            # Ideal 0% amplitude error: P1 = 0.5 on both arms
            out[j.job_id] = {"0" * 18: 8192, "1" * 18: 8192}
        elif j.meta.get("probe") == "cz_quad_phase":
            # Ideal 4xCZ = I on |++>: Arm A (X) -> a=0, b in {0,1}; Arm B (Y) -> a in {0,1}, b in {0,1}
            # Half with b=0, half with b=1 across all pairs -> exact delta_CZ = 0, phi_local = 0
            k_h = n // 2
            a_x0 = "".join("0" for _ in range(k_h))
            a_x1 = "".join("1" if (idx % 2 == 0) else "0" for idx in range(k_h))  # MSB: even pos is b (odd bit index)
            out[j.job_id] = {a_x0 + a_x0: 4096, a_x1 + a_x1: 4096, ("1" * k_h) + a_x0: 4096, ("0" * k_h) + a_x1: 4096}
        elif j.job_id == "M8_03_mermin3_XXX_XYY_q146":
            # XXX=+1 (000), XYY=-1 (001) -> MSB: b5b4b3=001, b2b1b0=000
            out[j.job_id] = {"001000": 15000, "000000": 1384}
        elif j.job_id == "M8_04_mermin3_YXY_YYX_q146":
            # YXY=-1 (001), YYX=-1 (001) -> MSB: 001001
            out[j.job_id] = {"001001": 15000, "000000": 1384}
        else:
            out[j.job_id] = {"0" * n: 15500, "1" * n: 884}
    return out


# =============================================================================
# 5. CLI Interface (generate / selftest / analyze / run-qi)
# =============================================================================

def cmd_generate(args: argparse.Namespace) -> int:
    jobs = build_suite(args.profile, include_overlap_regression=args.include_overlap_regression)
    out_dir = Path(args.out)
    cq_dir = out_dir / "circuits"
    cq_dir.mkdir(parents=True, exist_ok=True)

    manifest_jobs = []
    for idx, j in enumerate(jobs, start=1):
        errs = audit_cqasm_firewalls(j)
        if errs:
            raise RuntimeError("Firewall violation:\n" + "\n".join(errs))
        fname = f"{idx:02d}_{j.job_id}.cq"
        (cq_dir / fname).write_text(j.cqasm, encoding="utf-8")
        entry = asdict(j)
        entry["file"] = f"circuits/{fname}"
        manifest_jobs.append(entry)

    manifest = {
        "suite": "TUNA9-XRAY",
        "version": "1.2.0",
        "profile": args.profile,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "recommended_shots_per_job": 16384,
        "estimated_tuna9_exec_minutes": round(len(jobs) * 9.0 / 60.0, 1),
        "total_jobs": len(jobs),
        "jobs": manifest_jobs,
    }
    mpath = out_dir / "manifest.json"
    mpath.write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"[OK] Generated {len(jobs)} cQASM 3.0 diagnostic circuits ({args.profile}) in {out_dir}")
    print(f"     Manifest: {mpath} | Est. Tuna-9 execution time: ~{manifest['estimated_tuna9_exec_minutes']} min")
    return 0


def cmd_analyze(args: argparse.Namespace) -> int:
    manifest = json.loads(Path(args.manifest).read_text(encoding="utf-8"))
    raw = json.loads(Path(args.results).read_text(encoding="utf-8"))
    jobs = [DiagnosticJob(
        job_id=j["job_id"], module=j["module"], title=j["title"], profile=j["profile"],
        allow_rz=j["allow_rz"], cqasm=j["cqasm"], n_bits=j["n_bits"], meta=j["meta"], sha256=j["sha256"]
    ) for j in manifest["jobs"]]

    # Support either {job_id: counts} or {"jobs": [{"job_id"/"name": ..., "counts": ...}]}
    if isinstance(raw, dict) and "jobs" in raw and isinstance(raw["jobs"], list):
        res_map = {(x.get("job_id") or x.get("name")): x["counts"] for x in raw["jobs"]}
    else:
        res_map = raw

    report = analyze_results(jobs, res_map, bit_order=args.bit_order, freq_ghz=args.freq_ghz)
    text = json.dumps(report, indent=2, ensure_ascii=False)
    if args.out:
        Path(args.out).write_text(text, encoding="utf-8")
        print(f"[OK] Saved diagnostic report to {args.out}")
    else:
        print(text)
    return 0


def cmd_run_qi(args: argparse.Namespace) -> int:
    """Optional sequential Quantum Inspire runner (requires official quantuminspire SDK & login)."""
    try:
        from quantuminspire.util.api.remote_backend import RemoteBackend  # type: ignore
    except Exception:
        print("[INFO] Quantum Inspire Python SDK (`quantuminspire`) is not installed in this environment.")
        print("       QuTech engineers can run the generated `circuits/*.cq` directly via Quantify / OpenSquirrel")
        print("       or Quantum Inspire CLI/API, save `{job_id: counts}` to JSON, and call `analyze`.")
        return 2
    manifest = json.loads(Path(args.manifest).read_text(encoding="utf-8"))
    backend = RemoteBackend()
    print(f"[RUN-QI] Ready to execute {len(manifest['jobs'])} sequential jobs on backend={args.backend}, shots={args.shots}")
    print("         Please pass --confirm-live to actually submit jobs to hardware.")
    if not args.confirm_live:
        return 0
    # Placeholder guard so accidental invocation never submits live hardware jobs without explicit confirmation
    raise NotImplementedError("Bind your Quantum Inspire project/backend_type_id here or execute circuits/*.cq via QI CLI.")


def main() -> int:
    ap = argparse.ArgumentParser(description="TUNA9-XRAY v1.0 Unified QPU Diagnostic Suite")
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_gen = sub.add_parser("generate", help="Generate cQASM 3.0 circuits and manifest.json")
    p_gen.add_argument("--profile", choices=["quick", "full"], default="quick")
    p_gen.add_argument("--out", default="./tuna9_xray_out")
    p_gen.add_argument("--include-overlap-regression", action="store_true",
                       help="Include intentional DEAD-67 0-gap repeated-measure regression test")
    p_gen.set_defaults(func=cmd_generate)

    p_st = sub.add_parser("selftest", help="Run firewall, topology, statevector & analyzer self-tests")
    p_st.set_defaults(func=lambda _: run_selftest())

    p_an = sub.add_parser("analyze", help="Analyze Quantum Inspire raw histogram JSON")
    p_an.add_argument("--manifest", required=True)
    p_an.add_argument("--results", required=True)
    p_an.add_argument("--bit-order", choices=["msb", "lsb"], default="msb")
    p_an.add_argument("--freq-ghz", type=float, default=DEFAULT_FREQ_GHZ)
    p_an.add_argument("--out", default=None)
    p_an.set_defaults(func=cmd_analyze)

    p_qi = sub.add_parser("run-qi", help="Sequential Quantum Inspire runner helper")
    p_qi.add_argument("--manifest", required=True)
    p_qi.add_argument("--backend", default="Tuna-9")
    p_qi.add_argument("--shots", type=int, default=16384)
    p_qi.add_argument("--confirm-live", action="store_true")
    p_qi.set_defaults(func=cmd_run_qi)

    args = ap.parse_args()
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
