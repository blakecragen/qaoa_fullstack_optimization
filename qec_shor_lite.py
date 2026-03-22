from qiskit import QuantumCircuit, QuantumRegister

def encode_bitflip(qc, block):
    q0, q1, q2 = block
    qc.cx(q0, q1)
    qc.cx(q0, q2)

def encode_phaseflip(qc, block):
    q0, q1, q2 = block
    qc.h(q0); qc.h(q1); qc.h(q2)
    qc.cx(q0, q1)
    qc.cx(q0, q2)
    qc.h(q0); qc.h(q1); qc.h(q2)

def apply_shor_lite_qec(qc, G=None, backend=None, debug=False, mode="bit"):
    n_logical = qc.num_qubits

    phys = QuantumRegister(3 * n_logical, "rep3")
    new_qc = QuantumCircuit(phys, *qc.cregs)

    block_map = {
        L: [phys[3*L + k] for k in range(3)]
        for L in range(n_logical)
    }

    if debug:
        print(f"[QEC] Shor-Lite mode={mode} for {n_logical} logical qubits.")
        for L in block_map:
            print(f"  L{L}: {block_map[L]}")

    for L in range(n_logical):
        block = block_map[L]
        if mode == "bit":
            encode_bitflip(new_qc, block)
        elif mode == "phase":
            encode_phaseflip(new_qc, block)

    for inst, qargs, cargs in qc.data:
        name = inst.name.lower()

        if name in ("measure", "barrier"):
            continue

        logical_indices = [qc.find_bit(q).index for q in qargs]

        if len(logical_indices) == 1:
            L = logical_indices[0]
            block = block_map[L]

            if name in ("h", "rx", "ry", "rz"):
                for qb in block:
                    new_qc.append(inst.__class__(*inst.params), [qb])
            else:
                for qb in block:
                    new_qc.append(inst.__class__(*inst.params), [qb])

        elif len(logical_indices) == 2:
            L0, L1 = logical_indices
            block0 = block_map[L0]
            block1 = block_map[L1]

            if name in ("cz", "cx", "cp"):
                for q0, q1 in zip(block0, block1):
                    new_qc.cz(q0, q1)

    new_qc.measure_all()

    return new_qc
