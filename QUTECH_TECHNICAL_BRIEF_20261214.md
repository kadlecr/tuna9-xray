# QuTech Tuna-9 Cross-Outage Technical Brief (Dec 10–12 vs. Dec 14, 2026)

**Author:** Robert Kadlec (Masaryk University · ORCID: `0009-0003-9245-8130`)  
**Repository:** https://github.com/Ikaro2023/tuna9-xray  
**Zenodo Archives:**
- Paper #1 (Longitudinal 774-job characterization): https://doi.org/10.5281/zenodo.25218197
- Paper #3 (Readout co-measurement & multi-neighbor bounds): https://doi.org/10.5281/zenodo.25218331
- Paper #5 (Restless IQP, XY4 contrast, dirty-bridge & Lean 4 AQEC): https://doi.org/10.5281/zenodo.25218366
- `TUNA9-XRAY v1.1.0` software & live Dec 14 datasets: https://doi.org/10.5281/zenodo.25218579
- 1Q orientation parity note (`s_X s_Y s_Z = -1`): https://doi.org/10.5281/zenodo.25024120

---

### Glossary of Protocol Terms
- **Reload transfer ($\Delta P_{01}$):** Excess `(q[1]=0, q[4]=1)` population produced by `X1; 5×CZ(1,4); X1; 5×CZ(1,4)` minus duration-matched `X1; 5×CZ(1,4); X1; wait(300 ns)`, counterbalanced in `AB`/`BA` within-shot order.
- **Outcome-conditioned late loss $P(q_{4l}=0 \mid 1,1)$:** Probability that a late verification readout of q[4] (`600 ns` after simultaneous `measure q[2], q[4]`) returns `0` given both early readouts returned `1`, compared against the `11.25%` analytic $T_1$+RO null and `13.46%` matched `(q2_e=0, q4_e=1)` control.
- **Pre-flip control (`X-MCM-X`):** Wrapping `measure q[2]` with `X q[2]` before/after (relabeling classical bit $b \mapsto b \oplus 1$ for syndrome ancillas).
- **Conditional drop ($s \to \text{mcm}(t)$):** $P(s_{\text{late}}=1 \mid t_{\text{early}}=1) - P(s_{\text{late}}=1 \mid t_{\text{early}}=0)$ with spectator $s$ prepared in `|1⟩`.

### Table A. Single-Qubit Snapshot (Dec 14, 2026, 10:28–11:22 UTC, 54-min Window)

| Qubit | Start RO (%) | End−Start (pp) | Two-Point $T_1$ (μs) | Principal-Branch $\Delta f$ (kHz) | 320 ns Ramsey Vis. (%) | Observational Notes vs. Dec 10–12 |
|---|---:|---:|---:|---:|---:|---|
| q[0] | 98.57 | +0.09 | 18.5 | −275 (320 ns: +38) | 92.7 | 0/30 latches during 54-min window (was intermittent 0%/100%) |
| q[1] | 98.56 | +0.01 | 13.1 | +715 | 97.1 | Persistent static drive–qubit detuning (~630–800 kHz) |
| q[2] | 97.00 | +1.55 | 18.8 | −31 | 90.3 | Transient RTN dip (~7 μs) seen in later XY4 batch |
| q[3] | 85.81 | −0.81 | 1.9 | +46 | 77.5 | >10 pp non-exponential initial intercept drop; paired XY4 null |
| q[4] | 98.78 | 0.00 | 13.7 | −126 | 96.9 | 0.00 pp drift; post-hoc 1,760 ns q[8] sentinel CI `[−0.44, +0.59]` pp |
| q[5] | 97.31 | +0.23 | 23.0 | +76 | 97.2 | `Y90` reset-less chain (`P(1)≈48–51%`) lag-1 corr `0.027 ± 0.008` (was `0.076`) |
| q[6] | 97.42 | −0.03 | 18.5 | +158 | 95.6 | Clean anchor qubit |
| q[7] | 96.53 | −0.22 | 2.5 | +291 | 19.3 | RO stabilized (was 18.1 pp SD); 60.1% bare Z-error echoed to 6.5% |
| q[8] | 97.71 | −0.10 | 14.8 | +158 | 97.0 | Clean corner qubit; −76 pp conditional drop on mcm(q[7]) |

### Table B. Two-Qubit `10×CZ` (`600 ns`, `|10⟩`) Screen vs. Analytic $T_1 \times \text{RO}_1$ Baseline (Dec 14, 7 Quick-Profile Edges)

| Edge $(u,v)$ | Expected $T_1 \times \text{RO}_1$ (%) | Observed $P(q_u=1)$ (%) | Deficit (pp) | Partner $P(q_v=1)$ (%) | Notes |
|---|---:|---:|---:|---:|---|
| `CZ(0,1)` | 94.9 | $90.14 \pm 0.23$ | −4.8 | $1.84 \pm 0.11$ | Clean |
| `CZ(0,2)` | 94.9 | $91.39 \pm 0.22$ | −3.6 | $2.20 \pm 0.12$ | Clean |
| `CZ(5,7)` | 95.8 | $93.27 \pm 0.20$ | −2.5 | $0.78 \pm 0.07$ | Clean |
| `CZ(6,8)` | 93.0 | $78.20 \pm 0.32$ | −14.8 | $0.79 \pm 0.07$ | Moderate loss |
| `CZ(3,6)` | 54.8 | $39.64 \pm 0.38$ | −15.2 | $1.15 \pm 0.08$ | Largely q[3] $T_1$ + RO |
| **`CZ(2,4)`** | **93.3** | **$62.16 \pm 0.38$** | **−31.1** | **$23.46 \pm 0.33$** | **Partner excitation consistent with transfer** |
| **`CZ(1,4)`** | **93.1** | **$32.42 \pm 0.37$** | **−60.7** | **$0.81 \pm 0.07$** | **Dark loss + reload (`+6.97 pp`)** |

### Three Targeted Questions for the QuTech Hardware Team
1. What are the idle/CZ bias points, `0–1`/`1–2` frequencies, and approximate $T_1$ of coupler $c_{1,4}$ (and did `CZ(2,4)` or `CZ(1,4)` recalibrate during the Dec 12–13 downtime)?
2. What are the qubit and readout-resonator frequencies of `(q[2], q[4], q[5])` and `(q[7], q[8])`, and could `q[8] → mcm(q[7])` (`−76 pp` conditional drop) reflect a resonator/coupler collision or a readout/register interaction?
3. On Tuna backends, which side (`Tuna-9` vs. `QX emulator`) matches the intended cQASM 3.0 $R_z(\theta) = e^{-i\theta Z/2}$ sign convention, and is an optional 3-state (`0/1/2`) or raw IQ readout mode planned for Quantum Inspire?
