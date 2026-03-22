# QAOA Fullstack Optimization

**Authors:** Blake Cragen, Ramin Ayanzadeh
**Course:** CSCI 7000 — Fall 2025

## Overview

This project extends the circuit compilation methodologies from Alam et al.'s paper *"Circuit Compilation Methodologies for Quantum Approximate Optimization Algorithm"* (MICRO 2020) by adding Quantum Error Correction (QEC) on top of their QAIM and IP compilation passes.

The goal is to demonstrate that even minimal QEC integrated into application-specific QAOA compilation yields a significant improvement in approximation quality.

## Background

### QAOA Compilation Passes (Alam et al.)

The baseline paper introduces four compilation methodologies for QAOA circuits:

| Pass | Description |
|------|-------------|
| **QAIM** | Qubit mapping based on physical connectivity strengths — maps the most-active logical qubits to the most-interconnected physical qubits |
| **IP** (Instruction Parallelization) | Greedily reduces circuit depth by parallelizing ZZ-block gate execution |
| **IC** (Incremental Compilation) | Greedily executes gates based on neighboring qubits, performs swaps, then stitches instructions |
| **VIC** (Variation-Aware IC) | Like IC but factors in hardware error rates to optimize swap and gate choices |

These passes are composable — QAIM runs first to produce a hardware-aware qubit layout, followed by one of IP/IC/VIC to reduce depth or improve fidelity.

### Quantum Error Correction

QEC corrects hardware errors (bit flips and phase flips) dynamically. Key concepts:

- A **bit flip** is equivalent to an X Gate — correctable by reapplying X.
- A **phase flip** is equivalent to a Z Gate — correctable by reapplying Z.
- **Shor's [9,1,3] code** encodes one logical qubit into 9 physical qubits using a majority-vote scheme.

## Motivation

Alam et al.'s work improves QAOA execution via compilation, but does not incorporate QEC. This project asks: **what happens when we add QEC on top of QAIM + IP?**

## Methodology

### Passes Implemented

1. **QAIM** (`qaim_pass.py`) — Reimplemented from Alam et al. Maps logical qubits to physical qubits by:
   - Computing logical qubit importance (number of two-qubit gate interactions).
   - Computing physical qubit connectivity strengths (first + second neighbors).
   - Assigning the most-active logical qubits to the most-connected physical qubits, using Floyd-Warshall distance to minimize routing overhead.

2. **IP** (`ip_pass.py`) — Reimplemented from Alam et al. Reduces circuit depth by:
   - Extracting all ZZ blocks (CX–RZ–CX triples).
   - Ranking blocks by qubit activity profile.
   - Greedily packing blocks into parallel layers where no qubit conflicts exist.

3. **Shor's Lite QEC** (`qec_shor_lite.py`, `qec_shor_pass.py`) — A reduced 3-qubit majority-vote QEC to work around the AER simulator's 30-qubit limit (the full [9,1,3] code would require too many qubits). Can correct **either** bit flips **or** phase flips (not both simultaneously).

### Simulation Setup

Three run types were evaluated for each graph topology and weight distribution:

| Run Type | Description |
|----------|-------------|
| **Ideal** | QAOA with passes on an ideal AerSimulator (MPS method) |
| **Noisy** | QAOA with passes simulated on the `ibm_torino` noise model |
| **Ref** | Ground-truth QAOA on an ideal simulator (no passes) |

Graph topologies tested: `3reg`, `er`, `sk`, `ba`
Weight distributions: `random`, `uniform`, `gaussian`
Parameters: N=4, P=1

## Results

Performance is measured as the **% difference** in approximation ratio (AR) between each run type and the reference:

| Configuration | Geo Mean % Diff (Ideal vs Ref) | Geo Mean % Diff (Noisy vs Ref) |
|---------------|-------------------------------|-------------------------------|
| QAIM only | 47.62% | 47.7% |
| QAIM + IP | 48.02% | 46.18% |
| QAIM + IP + Shor's Lite (bit flips) | **5.43%** | **5.79%** |
| QAIM + IP + Shor's Lite (phase flips) | **4.92%** | **4.68%** |

Adding Shor's Lite QEC reduced the approximation ratio gap from ~47–48% down to ~5%, a roughly **9–10× improvement**.

## Conclusion

Even minimal QEC (3-qubit majority-vote Shor's Lite) combined with application-specific compilation dramatically closes the gap between compiled QAOA and the ideal reference. This suggests that more robust QEC methods (e.g., full Shor's [9,1,3] code, surface codes) could further reduce errors and make QAOA significantly more viable on near-term hardware.

## File Structure

```
.
├── qaoa_core.py        # QAOA circuit builder, optimizer, and runner
├── qaim_pass.py        # QAIM qubit mapping pass
├── ip_pass.py          # IP instruction parallelization pass
├── qec_shor_lite.py    # Shor's Lite QEC circuit construction
├── qec_shor_pass.py    # QEC pass wrapper for the QAOA pipeline
└── test_qaoa.py        # Test harness for all pass combinations
```

## Dependencies

- [Qiskit](https://qiskit.org/) (`qiskit`, `qiskit-aer`)
- `qiskit-ibm-runtime`
- `numpy`, `scipy`

Install with:
```bash
pip install qiskit qiskit-aer qiskit-ibm-runtime numpy scipy
```

## References

1. M. Alam, A. Ash-Saki and S. Ghosh, "Circuit Compilation Methodologies for Quantum Approximate Optimization Algorithm," *MICRO 2020*, pp. 215–228. DOI: [10.1109/MICRO50266.2020.00029](https://doi.org/10.1109/MICRO50266.2020.00029)
2. [9,1,3] Shor Code — [Error Correction Zoo](https://errorcorrectionzoo.org/c/shor_nine)
