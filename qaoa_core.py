import numpy as np
from scipy.optimize import minimize

from qiskit import QuantumCircuit, transpile
from qiskit_aer import AerSimulator
from qiskit_ibm_runtime import QiskitRuntimeService


def decode_shor_lite(bitstring, n_logical):
    clean = "".join(c for c in bitstring if c in ("0", "1"))

    decoded = []
    for L in range(n_logical):
        block = clean[3*L : 3*L + 3]
        ones = block.count("1")
        decoded.append(1 if ones >= 2 else 0)

    return decoded


class QAOA:
    def __init__(self, backend_name="ideal", ibm_backend="ibm_torino", compiler_passes=None):

        self.backend_name = backend_name
        self.ibm_backend_name = ibm_backend
        self.compiler_passes = compiler_passes or []

        if backend_name == "ideal":
            self.backend = AerSimulator(method="matrix_product_state")
            print("[QAOA] Using ideal AerSimulator (MPS).")
            print("[QAOA] Supports large QEC circuits safely.")

        elif backend_name == "noisy":
            print(f"[QAOA] Loading IBM backend noise model: {ibm_backend}")

            service = QiskitRuntimeService(channel="ibm_quantum_platform")
            ibm_backend_obj = service.backend(ibm_backend)

            self.backend = AerSimulator.from_backend(ibm_backend_obj)

            print(f"[QAOA] Simulating noisy backend '{ibm_backend}'. "
                  f"(Coupling map + noise model active)")

        else:
            raise ValueError("backend_name must be 'ideal' or 'noisy'.")


    def draw_circuit(self, qc, title="Circuit"):
        print("\n" + "="*40)
        print(f"[QAOA] {title}")
        print("="*40)
        try:
            print(qc.draw("text"))
        except:
            pass
        print("="*40 + "\n")


    def qaoa_layer(self, circ, G, gamma, beta):
        for (u, v) in G.edges():
            circ.cx(u, v)
            circ.rz(2 * gamma, v)
            circ.cx(u, v)

        for q in G.nodes():
            circ.rx(2 * beta, q)

    def build_qaoa_circuit(self, G, p, gammas, betas):
        n = len(G.nodes())
        qc = QuantumCircuit(n)

        qc.h(range(n))

        for i in range(p):
            self.qaoa_layer(qc, G, gammas[i], betas[i])

        qc.measure_all()
        return qc


    def evaluate_cost(self, bit_list, G):
        score = 0
        for (u, v) in G.edges():
            if bit_list[u] != bit_list[v]:
                score += 1
        return score


    def expectation_from_counts(self, counts, G):
        total = sum(counts.values())
        exp = 0

        n_logical = len(G.nodes())

        for bitstring, count in counts.items():

            logical_bits = decode_shor_lite(bitstring, n_logical)

            value = self.evaluate_cost(logical_bits, G)
            exp += count * value

        return exp / total


    def run_qaoa(self, G, p, gammas, betas, shots=10**4, debug=False):

        qc = self.build_qaoa_circuit(G, p, gammas, betas)

        if debug:
            self.draw_circuit(qc, "Raw circuit before passes")

        layout = None

        for compiler_pass in self.compiler_passes:
            out = compiler_pass(qc, G, self.backend, debug=False)

            if isinstance(out, tuple):
                qc, layout = out
            else:
                qc = out

            if debug:
                self.draw_circuit(qc, f"After {compiler_pass.__name__}")

        if self.backend_name == "ideal":
            tqc = transpile(qc, optimization_level=0)

        else:
            tqc = transpile(qc, self.backend)

        if debug:
            self.draw_circuit(tqc, "Final transpiled circuit")

        result = self.backend.run(tqc, shots=shots).result()
        counts = result.get_counts()

        return counts, self.expectation_from_counts(counts, G)


    def optimize(self, G, p, shots=10**4, maxiter=40, debug=False):

        def objective(params):
            gammas = params[:p]
            betas = params[p:]
            _, exp = self.run_qaoa(G, p, gammas, betas, shots=shots, debug=False)
            return -exp

        params0 = np.random.uniform(0, np.pi, size=2*p)

        result = minimize(
            objective,
            params0,
            method="COBYLA",
            options={"maxiter": maxiter}
        )

        best = result.x
        gammas = best[:p]
        betas = best[p:]

        counts, final_exp = self.run_qaoa(G, p, gammas, betas, shots=shots, debug=debug)

        return {
            "optimal_gammas": gammas,
            "optimal_betas": betas,
            "final_expectation": final_exp,
            "counts": counts,
            "optimizer_result": result,
        }
