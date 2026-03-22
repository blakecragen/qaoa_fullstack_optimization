from qiskit import QuantumCircuit, QuantumRegister


def shor_encode_block(qc, block):
    q0, q1, q2, q3, q4, q5, q6, q7, q8 = block

    qc.cx(q0, q1)
    qc.cx(q0, q2)

    qc.h(q0)
    qc.h(q1)
    qc.h(q2)

    qc.cx(q0, q3); qc.cx(q0, q6)
    qc.cx(q1, q4); qc.cx(q1, q7)
    qc.cx(q2, q5); qc.cx(q2, q8)


def expand_single_qubit_gate(new_qc, inst, block, params=None):
    for qb in block:
        if params is None:
            new_qc.append(inst.__class__(), [qb])
        else:
            new_qc.append(inst.__class__(*params), [qb])


def expand_cphase(new_qc, block0, block1):
    for q0, q1 in zip(block0, block1):
        new_qc.cz(q0, q1)



def apply_shor_qec(qc, G=None, backend=None, debug=False):
    n_logical = qc.num_qubits

    phys_reg = QuantumRegister(9 * n_logical, "shor")
    new_qc = QuantumCircuit(phys_reg, *qc.cregs)

    block_map = {
        L: [phys_reg[9 * L + k] for k in range(9)]
        for L in range(n_logical)
    }

    if debug:
        print(f"[QEC] Encoding {n_logical} logical qubits → {9*n_logical} physical qubits")
        for L in block_map:
            print(f"  L{L}: {block_map[L]}")

    for L in range(n_logical):
        shor_encode_block(new_qc, block_map[L])

    for inst, qargs, cargs in qc.data:
        name = inst.name.lower()

        if name in ("measure", "barrier"):
            if debug:
                print(f"[QEC] Skipping non-unitary op: {name}")
            continue

        logical_indices = [qc.find_bit(q).index for q in qargs]

        if len(logical_indices) == 1:
            L = logical_indices[0]
            block = block_map[L]

            if name == "h":
                expand_single_qubit_gate(new_qc, inst, block)

            elif name in ("rx", "ry", "rz"):
                expand_single_qubit_gate(new_qc, inst, block, params=inst.params)

            else:
                expand_single_qubit_gate(new_qc, inst, block, params=inst.params)

        elif len(logical_indices) == 2:
            L0, L1 = logical_indices
            block0 = block_map[L0]
            block1 = block_map[L1]

            if name in ("cz", "cx", "cp"):
                expand_cphase(new_qc, block0, block1)

    if debug:
        print("[QEC] Adding measure_all() to encoded circuit.")
    new_qc.measure_all()

    return new_qc
