import numpy as np
from qiskit.circuit import QuantumCircuit


def extract_zz_blocks(qc):
    ops = qc.data
    n = len(ops)

    blocks = [] 
    skip_indices = set()

    i = 0
    while i < n - 2:
        if i in skip_indices:
            i += 1
            continue

        inst1, qargs1, _ = ops[i]
        inst2, qargs2, _ = ops[i + 1]
        inst3, qargs3, _ = ops[i + 2]

        if inst1.name == "cx" and inst2.name == "rz" and inst3.name == "cx":

            if qargs1[0] == qargs3[0] and qargs1[1] == qargs3[1]:

                control = qargs1[0]
                target = qargs1[1]
                angle = inst2.params[0]

                block = {
                    "control": control,
                    "target": target,
                    "angle": angle,
                    "ops": [        
                        (inst1, qargs1),
                        (inst2, qargs2),
                        (inst3, qargs3),
                    ],
                    "indices": (i, i + 1, i + 2)
                }
                blocks.append(block)

                skip_indices.update([i, i + 1, i + 2])
                i += 3
                continue

        i += 1

    return blocks, skip_indices

def extract_remaining_ops(qc, skip_indices):
    remaining = []
    for idx, (inst, qargs, cargs) in enumerate(qc.data):
        if idx not in skip_indices:
            remaining.append((inst, qargs, cargs))
    return remaining


def program_profile(qc, blocks):
    counts = np.zeros(qc.num_qubits)
    for b in blocks:
        i = qc.find_bit(b["control"]).index
        j = qc.find_bit(b["target"]).index
        counts[i] += 1
        counts[j] += 1
    return counts


def rank_blocks(qc, blocks, profile):
    ranked = []
    for b in blocks:
        i = qc.find_bit(b["control"]).index
        j = qc.find_bit(b["target"]).index
        score = profile[i] + profile[j]
        ranked.append((score, b))
    ranked.sort(key=lambda x: -x[0]) 
    return [b for (_, b) in ranked]


def pack_blocks(qc, ranked_blocks, MOQ):
    layers = [[] for _ in range(MOQ)]
    occupied = [set() for _ in range(MOQ)]
    leftover = []

    for b in ranked_blocks:
        i = qc.find_bit(b["control"]).index
        j = qc.find_bit(b["target"]).index

        placed = False
        for L in range(MOQ):
            if (i not in occupied[L]) and (j not in occupied[L]):
                layers[L].append(b)
                occupied[L].add(i)
                occupied[L].add(j)
                placed = True
                break

        if not placed:
            leftover.append(b)

    return layers, leftover

def apply_ip(qc, G=None, backend=None, debug=False):
    blocks, skip_indices = extract_zz_blocks(qc)

    if debug:
        print(f"[IP] Found {len(blocks)} ZZ blocks")
        print(f"[IP] Skip indices = {sorted(skip_indices)}")

    if len(blocks) == 0:
        return qc

    remaining_ops = extract_remaining_ops(qc, skip_indices)

    profile = program_profile(qc, blocks)
    MOQ = int(max(profile)) if max(profile) > 0 else 1

    if debug:
        print(f"[IP] Profile = {profile}")
        print(f"[IP] MOQ = {MOQ}")

    ranked = rank_blocks(qc, blocks, profile)

    all_layers = []
    leftover = ranked

    while len(leftover) > 0:
        layers, leftover = pack_blocks(qc, leftover, MOQ)
        all_layers.extend(layers)

        if debug:
            print(f"[IP] Added {len(layers)} layers, leftover = {len(leftover)}")

    new_qc = QuantumCircuit(*qc.qregs, *qc.cregs)

    for layer in all_layers:
        for b in layer:
            for inst, qargs in b["ops"]:
                new_qc.append(inst, qargs)

    for inst, qargs, cargs in remaining_ops:
        new_qc.append(inst, qargs, cargs)

    if debug:
        print("[IP] Rebuild complete")

    return new_qc
