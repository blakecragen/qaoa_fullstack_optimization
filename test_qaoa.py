import numpy as np
import networkx as nx
import pandas as pd
import argparse

from qaoa_core import QAOA
from qaim_pass import apply_qaim
from qaim_pass import print_physical_strengths
from ip_pass import apply_ip
# from qec_shor_pass import apply_shor_qec
from qec_shor_lite import apply_shor_lite_qec


from qiskit import QuantumCircuit, transpile
from qiskit_aer import AerSimulator


def manual_qaoa_reference(G, p, gammas, betas, shots=10**4):
    n = len(G.nodes())
    qc = QuantumCircuit(n)
    qc.h(range(n))

    for layer in range(p):
        gamma, beta = gammas[layer], betas[layer]

        for (u, v, data) in G.edges(data=True):
            w = data["weight"]
            qc.cx(u, v)
            qc.rz(2 * gamma * w, v)
            qc.cx(u, v)

        for q in G.nodes():
            qc.rx(2 * beta, q)

    qc.measure_all()

    sim = AerSimulator()
    tqc = transpile(qc, sim)
    counts = sim.run(tqc, shots=shots).result().get_counts()

    total = sum(counts.values())
    exp = 0
    for bit, c in counts.items():
        arr = [int(b) for b in bit[::-1]]
        score = sum(1 for (u, v) in G.edges() if arr[u] != arr[v])
        exp += c * score
    return exp / total

def apply_weights(G, mode):
    for u, v in G.edges():
        if mode == "random":
            G[u][v]["weight"] = np.random.choice([-1, 1])
        elif mode == "uniform":
            G[u][v]["weight"] = np.random.uniform(-1, 1)
        elif mode == "gaussian":
            G[u][v]["weight"] = np.random.normal(0, 1)
    return G

def make_graph(topology, n):
    if topology == "3regular":
        return nx.random_regular_graph(3, n)
    if topology == "er":
        return nx.erdos_renyi_graph(n, p=0.5)
    if topology == "sk":
        return nx.complete_graph(n)
    if topology == "ba":
        return nx.barabasi_albert_graph(n, m=1)
    raise ValueError("Unknown topology")


def make_shor_lite_pass(mode):
    mode = mode.upper()
    if mode == "X":
        qec_mode = "bit"
    elif mode == "Z":
        qec_mode = "phase"
    else:
        raise ValueError("QEC mode must be 'X' or 'Z'.")

    def qec_pass(qc, G, backend, debug=False):
        return apply_shor_lite_qec(qc, G, backend, debug=debug, mode=qec_mode)

    return qec_pass


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="QEC mode selector")

    parser.add_argument(
        "--mode",
        choices=["1", "2", "X", "Z"],
        required=True,
        help="Choose a mode: 1, 2 = no QEC modes; X = bit-flip QEC; Z = phase-flip QEC."
    )

    args = parser.parse_args()

    if args.mode == "1":
        passes_to_use = [
            apply_qaim,
        ]
    elif args.mode == "2":
        passes_to_use = [
            apply_qaim,
            apply_ip,
        ]
    elif args.mode == "X":
        passes_to_use = [
            apply_qaim,
            apply_ip,
            make_shor_lite_pass("X"),
        ]
    elif args.mode == "Z":
        passes_to_use = [
            apply_qaim,
            apply_ip,
            make_shor_lite_pass("Z"),
        ]

    topologies = ["3regular", "er", "sk", "ba"]
    weight_modes = ["random", "uniform", "gaussian"]

    p = 1
    n = 8
    shots = 10**2
    ibm_backend_name = "ibm_torino"
    debug_print = False

    print("\n======= QAOA TEST SUITE (IDEAL vs NOISY vs REFERENCE) =======\n")

    all_rows = []

    for topo in topologies:
        for wmode in weight_modes:

            print(f"\n=== Topology: {topo.upper()}  |  Weights: {wmode.upper()} ===")

            G = make_graph(topo, n)
            G = apply_weights(G, wmode)

            # 1) Ideal simulation

            q_ideal = QAOA(
                backend_name="ideal",
                compiler_passes=passes_to_use,
            )
            result_ideal = q_ideal.optimize(G, p=p, shots=shots, debug=False)
            ideal_exp = result_ideal["final_expectation"]
            gammas = result_ideal["optimal_gammas"]
            betas = result_ideal["optimal_betas"]

            print(f"  Ideal Expectation                = {ideal_exp:.4f}")

            # 2) Noisy simulation (simulated IBM backend)

            q_noisy = QAOA(
                backend_name="noisy",
                ibm_backend=ibm_backend_name,
                compiler_passes=passes_to_use,
            )
            result_noisy = q_noisy.optimize(G, p=p, shots=shots, debug=debug_print)
            noisy_exp = result_noisy["final_expectation"]

            print_physical_strengths(q_noisy.backend)

            print(f"  Noisy[{ibm_backend_name}] Expectation = {noisy_exp:.4f}")

            # 3) Reference (manual) QAOA
            
            ref_exp = manual_qaoa_reference(G, p, gammas, betas, shots)
            print(f"  Reference Expectation            = {ref_exp:.4f}")

            # Differences + Percent Differences
            
            diff_ideal_ref = abs(ideal_exp - ref_exp)
            diff_noisy_ideal = abs(noisy_exp - ideal_exp)
            diff_noisy_ref = abs(noisy_exp - ref_exp)

            pct_ideal_ref = 100 * diff_ideal_ref / abs(ref_exp) if ref_exp != 0 else 0
            pct_noisy_ideal = 100 * diff_noisy_ideal / abs(ideal_exp) if ideal_exp != 0 else 0
            pct_noisy_ref = 100 * diff_noisy_ref / abs(ref_exp) if ref_exp != 0 else 0

            all_rows.append({
                "Topology": topo,
                "Weights": wmode,
                "Ideal": ideal_exp,
                "Noisy": noisy_exp,
                "Reference": ref_exp,
                "Diff(Ideal-Ref)": diff_ideal_ref,
                "%Diff(Ideal-Ref)": pct_ideal_ref,
                "Diff(Noisy-Ideal)": diff_noisy_ideal,
                "%Diff(Noisy-Ideal)": pct_noisy_ideal,
                "Diff(Noisy-Ref)": diff_noisy_ref,
                "%Diff(Noisy-Ref)": pct_noisy_ref,
            })

    df = pd.DataFrame(all_rows)
    pd.set_option("display.precision", 4)

    print("\n\n==================== FINAL RESULTS TABLE ====================\n")
    print(df.to_string(index=False))
    print()
