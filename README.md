# TUNA9-XRAY v2.0.1 — Unified Gate-Level & Time-Resolved QPU Diagnostic Suite for QuTech Tuna-9

**Author / Origin:** Independent Quantum Hardware Characterization Program (`TUNA9-OMEGA`, >1,400 live jobs / >18.8M shots on QuTech `Tuna-9`, cQASM 3.0; `v1.1.0` live-verified 28/28 + 2/2 on December 14, 2026; `v2.0.1` real-time `raw_data` & compiler passes live-verified across Waves 1–8 on December 17, 2026).  
**Purpose:** A single, zero-dependency, self-contained gate-level characterization suite that QuTech / Quantum Inspire engineers can execute autonomously on `Tuna-9` (or `QX emulator` / Quantify) to screen readout latches, compiler parity, effective temperature/$T_1$, unaliased detuning, plasmon/$|2\rangle$ stress, mirror & Two-Mirror Pauli interferometry, pulse/flux tails & coupler reload memory, all 24 directed MCM backaction edges, and duration-matched system-level QEC/drift stability.

## Quick Start (3 Commands)

1. **Verify syntax, Tuna-9 hardware firewalls, topology coverage, and exact 9-qubit statevector targets:**
   ```bash
   python tuna9_xray_suite.py selftest
   ```
2. **Generate ready-to-run cQASM 3.0 circuits + SHA-256 manifest:**
   - **Quick daily / post-calibration check (`36` jobs, `~5.4 min` on Tuna-9 at `16,384` shots/job):**
     ```bash
     python tuna9_xray_suite.py generate --profile quick --out ./xray_quick
     ```
   - **Full deep X-ray (`72` jobs, `~10.8 min`, including all 12 native edges for `10×CZ`, unpooled Bell `F_LB`, and `4×CZ` conditional-phase demodulation + counterbalanced `M8_02`/`M8_02b` duration-matched `1,760 ns` shadow sentinel; add `--include-overlap-regression` for job `#73` testing the 0-gap repeated-measure guard):**
     ```bash
     python tuna9_xray_suite.py generate --profile full --out ./xray_full
     ```
3. **Run circuits sequentially on `Tuna-9` (or `QX emulator`) and generate the automated PASS/WARN/FAIL health card:**
   Save lossless raw bitstring counts as `{ "<job_id>": { "<bitstring>": count, ... } }` (MSB-first QI format, or pass `--bit-order lsb`) and run:
   ```bash
   python tuna9_xray_suite.py analyze --manifest ./xray_full/manifest.json --results ./results.json --out ./health_card.json
   ```

## Architecture & Built-In Hardware Guardrails

All circuits enforce empirical `Tuna-9` hardware and compiler constraints discovered during our campaign:
- **Zero-`Rz` physics isolation (`DEAD-60`, `DEAD-97`):** Only Module `M1` invokes `Rz`/`S`/`Sdag` (specifically to measure 3-axis parity $s_X s_Y s_Z = \pm 1$); every other module uses `0` `Rz` gates and `5°`-quantized angles.
- **Within-shot `A → reset → B` anti-drift interleaving (`DDRA-FRONTIER-INV-1`):** Eliminates multi-minute TLS/calibration jumps (`DEAD-61`, `DEAD-161`) by packing reference and test arms into one `bit[<=18]` shot, paired with counterbalanced `B → reset → A` arms where flux-tail order asymmetry (`DEAD-165`) is probed.
- **Scheduler safety (`DEAD-62`, `DEAD-67`):** Global barriers across all qubits (except staggered readout `M7_09` and parallel mid-MCM echo `M7_11` where active-qubit barriers intentionally allow overlap) and $\ge 600\,\text{ns}$ (`wait(30)`) ringdown between repeated measurements of the same qubit.
- **Explicit binary-readout caveat (`DEAD-73`, `DEAD-145`):** Module `M4` ($\delta_{IX}$ complement-pair plasmon/$|2\rangle$ stress screen) explicitly flags hits for internal 3-state IQ confirmation, because binary $\{I, X\}$ readout is blind at $r_2 = 0.5$ and cannot uniquely distinguish $|2\rangle$ leakage from contextual $X$ errors.

## Module Summary (`M0`–`M8`)

- **`M0` (SPAM, Latch, Checkerboard & Bit-Order):** All-9 `|0⟩`/`|1⟩` Start+End brackets via `bit[18]` (`q[0]` latch & drift detection) + `M0_02` bipartite checkerboard SPAM crosstalk (`checkerboard − uniform`) and non-palindromic asymmetric bit-order tagger (`q[0,1,4,8] = |1⟩`).
- **`M1` (ISA Orientation Parity & Reset):** Parallel 0-CZ `Rx(+90); Rz(±90); Ry(-90)` and named Clifford `X90; S/Sdag; mY90` across all 9Q, and within-shot `reset` residual check (+ optional `DEAD-67` overlap regression).
- **`M2` (Temperature, $T_1$ & Dirty-Sink Exhaust):** Equilibrium $P(|1\rangle) \to T_{\rm eff}$ upper bound, multi-point $T_1$ (`0, 1, 2, 4, 8 μs`) with non-exponential intercept detection (`DEAD-166`), isolated bipartite `5 μs` heating check, and `N18` 2-cycle `q[3]` cooler vs passive-reset spectator survival.
- **`M3` (Unaliased Detuning, Hahn Echo & Static `ZZ`):** Bipartite non-adjacent `320 ns` & `640 ns` X/Y Ramsey (unaliases $\Delta f_q$ without `ZZ`), `1.6 μs` Hahn echo, and neighbor-flipped `ZZ` shift.
- **`M4` (Plasmon / $|2\rangle$ Stress Screen):** 1Q DRAG stress (`32× X90/mX90`), duration-matched `640 ns` $T_1$ idle control, all `12` native couplers in `4` König edge-disjoint matchings (`10×CZ` in `|10⟩` and `|11⟩`), and fixed-`600 ns` `1×CZ` vs `2×CZ` nonlinearity check on `(1,4)`.
- **`M5` (Reflections I — Mirror RB + Pairwise Covariances, Two-Mirror Walsh, Linear 1Q Amp, Unpooled Bell `F_LB` & `4×CZ` Phase Demod):** `6Q` parallel vs serial `Mirror RB` ($D=2, 4$, now reporting all pairwise shot-level covariances `Cov(S_i, S_j)` and exact 8-cell delta-method 95% CI on `log R`), `6Q` zero-SWAP `Two-Mirror (K_I vs K_Z)` Bell-Walsh single-setting Pauli tomography, alternating-sign first-order linear 1Q pulse-area ladder (`M5_04a/b/c`: `n ∈ {1,3,9,11,17,19} × X90` with exact SPAM-cancelled `arcsin` signed $\hat{\varepsilon}_q$ across all 9Q), unpooled per-edge native Bell fidelity lower bound $F_{\Phi^+} \ge (\langle XX\rangle + \langle ZZ\rangle)/2$ (`M5_05..09`, all 12 edges), and same-pair complex `(X, Y | b ∈ {0,1})` `4×CZ` conditional-phase ($\hat{\delta}_{\rm CZ}$) & local Stark-phase ($\hat{\phi}_a$) demodulator (`M5_10..13`, all 12 edges).
- **`M6` (Reflections II — Tails, Ringdown & Short-Time Memory):** `K=8` reset-less lag-1 autocorrelation thermometer (`q[4]` vs `q[5]`), counterbalanced `AB/BA` `c_{1,4}` reload transfer + `300 ns vs 3.0 μs` decay, 4-arm zero-`Rz` Hadamard `{I, Z1, Z4, Z1Z4}` coupler-vs-exchange separation, and `XY8` vs `XX8` DD check.
- **`M7` (Directed MCM Backaction, Co-Measurement & Echo Rescue):** All `24` directed neighbor edges in `7` zero-collision groups (resolving both target lift and individual spectator conditional drop), `AK4` triple-bit `(1,1) → 0` collapse, `AN1B` `400 ns` staggered co-measurement, `X-MCM-X` occupancy blockade, and mid-MCM Hahn echo rescue.
- **`M8` (System Integration & Drift Seismology):** `bit[18]` `3×3` reset-less packing, duration-matched (`1,760 ns`) `q[8]` Shadow Sentinel crosstalk audit (live-verified at `+0.073 ± 0.264 pp`, `z = +0.28σ` in `AB/BA`), 2-job zero-`Rz` `Mermin-3` witness (`3.219 ± 0.009` live post-outage), `R=4` reset-free repetition code (`Span-1` vs `Span-2` detector rate on identical shots), and 3 interleaved `3 μs` drift canaries ($\sigma_{\rm job}/\sigma_{\rm shot}$).

- **`M9` (Real-Time Chronological Sentinel — `tuna9_realtime_xray.py v2.0.1-M9`):** Exact distribution-free fixed-batch hybrid martingale (`E_hybrid` on paired filtration $\mathcal{F}_k$, reporting both Ville `L_max` and terminal e-value `L_end`) paired with full-bandwidth DFT periodogram scanning to catch both telegraphing/drifts and narrowband equatorial spurs.

## Changelog (`v2.0.1` — December 17, 2026)
- **Added `tuna9_realtime_xray.py v2.0.1-M9`:** Exact common-filtration $\mathcal{F}_k$ hybrid martingale (`E_hybrid`) + DFT sentinel and 5 live-validated `raw_data` circuits (all-9Q equatorial scan, `5×CZ(1,4)` bare vs. `I_XX`, paired `W8_05`-style consecutive-readout monitor, and `(2,4)||(5,7)` parallel crosstalk check).
- **Upgraded `tuna9_protected_compiler.py v2.0.0`:** Added `ParallelCZCrosstalkSerializerPass` (`(2,4)||(5,7)` serialization + `(4,7)||(6,8)` warning), `CZ46SeamGuardPass` (`wait(2)`), `RepeatedCZEchoPass` (`I_XX`), and `emit_clifford_single_x_cz_train` (`6/6` exact statevector self-tests `< 1e-12`).
- **Streamlined `tuna9_xray_suite.py` (`34` quick / `70` full jobs):** Retains `M0_02` checkerboard/bit-order check, `M5_01` pairwise covariances, `M5_04a/b/c` linear 1Q amplitude ladder, `M5_05..09` unpooled native Bell lower bounds, and `M5_10..13` `4×CZ` complex conditional-phase demodulator; moved the separate cross-qubit `±60°` orientation study out of the core suite.

## Changelog (`v1.1.0` — December 14, 2026)
- **Strict OpenSquirrel grammar compatibility:** Removed leading `//` comment lines before `version 3.0` and replaced bare `Y q[i]` in `M6_07` with `Rx(pi)` / `Ry(pi)` (all `59/59` generated circuits pass live OpenSquirrel parser rules).
- **Exact `1,760 ns` duration matching on `M8_02` Shadow Sentinel (+ counterbalanced `M8_02b` in `full`):** Eliminated a `920 ns` bare-vs-sentinel timing asymmetry discovered during the live Dec 14 scan (`-5.80 pp` artifact → `+0.073 ± 0.264 pp`, `z = +0.28σ` live verification in `Project 891271`).


## Published Zenodo Preprints & Lossless Datasets (December 14, 2026)

All lossless physical QuTech `Tuna-9` histograms (`0%` post-selection, `16,384` shots/job), readable PDFs, REVTeX `.tex` sources, `Lean 4.16.0` proofs, and offline reproduction scripts are archived permanently on Zenodo:

1. **Paper #1 — Longitudinal Gate-Level Characterization (774 jobs, Dec 10–14, v2.2.0):**  
   https://doi.org/10.5281/zenodo.25218197
2. **Paper #3 — Readout Correlations, Outcome-Conditioned Late Loss & Multi-Neighbor Bounds (v2.2.0):**  
   https://doi.org/10.5281/zenodo.25218331
3. **Paper #5 — Navigating the Passive Stabilization Ceiling (Restless IQP, XY4 Contrast, Compressed GHZ Dirty-Bridge & Lean 4 AQEC Bounds, v1.2.0):**  
   https://doi.org/10.5281/zenodo.25218366
4. **`TUNA9-XRAY v2.0.1` Software Archive:**  
   https://doi.org/10.5281/zenodo.25348905 *(all versions Concept DOI: https://doi.org/10.5281/zenodo.25218578)*
5. **Preprint #4 — Time-Resolved Diagnostics of Repeated & Parallel CZ Gates (Concept DOI):**  
   https://doi.org/10.5281/zenodo.25326224
6. **Prior 1Q Handedness Parity Note (`s_X s_Y s_Z = -1` vs. QX Emulator):**  
   https://doi.org/10.5281/zenodo.25024120

## Files in This Repository

- [`tuna9_xray_suite.py`](https://github.com/Ikaro2023/tuna9-xray/blob/main/tuna9_xray_suite.py) — Standalone zero-dependency cQASM 3.0 diagnostic generator & automated health-card analyzer (`v2.0.1`: `34` quick / `70` full jobs; firewall + exact statevector selftest PASS).
- [`tuna9_realtime_xray.py`](https://github.com/Ikaro2023/tuna9-xray/blob/main/tuna9_realtime_xray.py) — Real-time chronological `raw_data` sentinel (`v2.0.1-M9`: exact $\mathcal{F}_k$ hybrid martingale `E_hybrid` + DFT periodogram scan).
- [`tuna9_protected_compiler.py`](https://github.com/Ikaro2023/tuna9-xray/blob/main/tuna9_protected_compiler.py) — OpenSquirrel compiler guardrail utility (`v2.0.0`: Zero-`Rz`, `600 ns` ringdown, `(2,4)||(5,7)` serializer, `CZ(4,6)` seam guard, `I_XX` echo, and Clifford single-`X` generator).
- [`QUTECH_TECHNICAL_BRIEF_20261214.md`](https://github.com/Ikaro2023/tuna9-xray/blob/main/QUTECH_TECHNICAL_BRIEF_20261214.md) — Concise Dec 10–12 vs. Dec 14 per-qubit calibration tables, `10xCZ` vs. `T1 x RO` baseline table, glossary, and targeted hardware questions.
- [`tuna9_xray_quick_health_card_20261214.json`](https://github.com/Ikaro2023/tuna9-xray/blob/main/tuna9_xray_quick_health_card_20261214.json) — Machine-readable Dec 14, 2026 live quick-profile health card (`Project 891217`, 28 jobs = 458,752 shots).
