"""Independent finite checks for the manuscript.

This file uses the Python standard library. It checks seed combinatorics, every
boundary of one r=1 slot, and shifted wall placement. It does not certify any
asymptotic claim. Binary symplectic data track Pauli labels modulo phase.
"""

from itertools import product


def weight(v):
    return bin(v).count("1")


def forms(h):
    return [sum((weight(u & v) % 2) << (u - 1)
                for u in range(1, 2**h)) for v in range(2**h)]


def seed_checks(h):
    linear = forms(h)
    n = 2**h - 1
    ones = (1 << n) - 1
    logical_x = [ones ^ v for v in linear]
    logical_z = [v for v in range(1, 1 << n) if weight(v) % 2
                 and all(weight(v & linear[1 << j]) % 2 == 0
                         for j in range(h))]
    assert min(map(weight, logical_x)) == 2**(h-1) - 1
    assert min(map(weight, logical_z)) == 3
    if h == 4:
        assert {weight(v) % 8 for v in linear} == {0}
        assert {weight(v) % 8 for v in logical_x} == {7}
        kernels = logical_x[1:]
        assert len(set(kernels)) == 15 and set(kernels) <= set(logical_z)
        triples = [v for v in logical_z if weight(v) == 3]
        assert len(triples) == 35
        for family in (kernels, triples):
            assert {sum((v >> j) & 1 for v in family) for j in range(n)} == {7}
    else:
        assert all(weight(a & b) % 2 == 0 for a, b in product(linear, repeat=2))
        assert set(logical_x) == set(logical_z)


def reduce_binary(v, basis):
    while v and v.bit_length() in basis:
        v ^= basis[v.bit_length()]
    return v


def complete(columns, n=15):
    basis, full = {}, []
    for v in list(columns) + [1 << i for i in range(n)]:
        u = reduce_binary(v, basis)
        if u:
            basis[u.bit_length()] = u
            full.append(v)
    assert len(full) == n and full[:len(columns)] == columns
    return full


def circuit(columns):
    """One valid sequential CNOT list, obtained by reducing the rows to I."""
    n = len(columns)
    rows = [sum(((v >> i) & 1) << j for j, v in enumerate(columns))
            for i in range(n)]
    ops = []

    def add(i, j):
        rows[j] ^= rows[i]
        ops.append((i, j))

    for j in range(n):
        if not (rows[j] >> j & 1):
            add(next(i for i in range(j+1, n) if rows[i] >> j & 1), j)
        for i in range(n):
            if i != j and rows[i] >> j & 1:
                add(j, i)
    assert rows == [1 << j for j in range(n)]
    ops.reverse()
    for i, target in enumerate(columns):
        x = 1 << i
        for a, b in ops:
            x ^= ((x >> a) & 1) << b
        assert x == target
    return ops


def path_check():
    """Keep each column as a bit mask over checks and logical X,Z."""
    n = 225
    f4, f3 = forms(4), forms(3)
    ac = [f4[1 << i] for i in range(4)]
    bc = [f3[1 << i] for i in range(3)] + [1 << 7]
    encode = circuit(complete([32767] + ac))
    to_coordinates = circuit(complete(ac + [32767]))[::-1]
    outer = to_coordinates + circuit(complete(bc + [127]))
    block = lambda j: list(range(15*j, 15*j+15))
    starts = [15*i for i in range(15)]
    x = [0]*n
    z = [0] + [1 << (i-1) for i in range(1, n)]
    x[0], z[0] = 1 << (n-1), 1 << n
    mask = (1 << (n-1)) - 1

    def layer(edges):
        for edge in edges:
            if len(edge) == 1:
                q = edge[0]
                x[q], z[q] = z[q], x[q]
            else:
                a, b = edge
                x[b] ^= x[a]
                z[a] ^= z[b]

    def encoder(wires):
        return [[(i,) for i in wires[1:5]]] + [
            [(wires[c], wires[t])] for c, t in encode]

    def rows():
        return [sum(((v >> j) & 1) << q for q, v in enumerate(x+z))
                for j in range(n+1)]

    for wires in [starts] + [block(i) for i in range(15)]:
        for gates in encoder(wires):
            layer(gates)
    initial = rows()
    basis = {}
    for r in initial[:-2]:
        v = reduce_binary(r, basis)
        assert v
        basis[v.bit_length()] = v

    def verify_boundary(idx, erased, steps):
        # On a fixed slot an exchange part restricts to one part of an
        # incident step. Phase, slot-CNOT, and idle parts give singletons.
        # Equal syndromes for two such errors must give equal logical bits.
        syndromes = {0: 0}

        def record(col):
            key, sig = col & mask, col >> (n - 1)
            assert syndromes.setdefault(key, sig) == sig

        for a, b in zip(x, z):
            for col in (a, b, a ^ b):
                record(col)
        for gates in (steps[idx-1], steps[idx]):
            # Disjointness of input supports in a single step.
            wires = [i for gate in gates for i in gate]
            assert len(wires) == len(set(wires))
            for gate in gates:
                if len(gate) != 2:
                    continue
                a, b = gate
                # A two-wire gate bounds the whole input cone, in either
                # orientation. Check both incident steps with one erasure rule.
                assert a//15 != b//15 or a//15 in erased
                for p, q in product((x[a], z[a], x[a]^z[a]),
                                    (x[b], z[b], x[b]^z[b])):
                    record(p ^ q)

        # Check erasure correctability independently of the Steane proof.
        # Row-reduce syndrome columns while carrying their logical bits.
        # A zero syndrome must leave both logical commutation bits zero.
        pivots = {}
        for j in erased:
            for wire in block(j):
                for col in (x[wire], z[wire]):
                    syn, sig = col & mask, col >> (n-1)
                    while syn:
                        k = syn.bit_length()
                        if k not in pivots:
                            pivots[k] = syn, sig
                            break
                        v, w = pivots[k]
                        syn, sig = syn ^ v, sig ^ w
                    if not syn:
                        assert sig == 0
        if idx == 1 + len(to_coordinates):
            # The data axis is the fifth coordinate (zero-based index 4).
            # A Z triple on labels 1,2,3 anticommutes only with logical X.
            i = block(4)[0]
            assert x[i] ^ x[i+1] ^ x[i+2] == 1 << (n-1)

    unitaries = [[]]
    convert = [list(zip(block(c), block(t))) for c, t in outer]
    unitaries.extend(convert)
    rotations = [None] * len(unitaries)
    for j in range(7):
        e = encoder(block(j))
        steps = e[::-1] + [[(15*j,)]] + e
        unitaries.extend(steps)
        rotations.extend([j] * len(steps))
    unitaries.extend(convert[::-1])
    rotations.extend([None] * len(convert))
    assert len(unitaries) == len(rotations)
    erased_counts = [0, 0, 0]
    for idx in range(len(unitaries) + 1):
        slot = idx % len(unitaries)
        erased = {rotations[slot-1], rotations[slot]} - {None}
        assert len(erased) <= 2
        if idx < len(unitaries):
            erased_counts[len(erased)] += 1
        verify_boundary(slot, erased, unitaries)
        if idx < len(unitaries):
            layer(unitaries[idx])
    assert erased_counts[2] == 6
    final = rows()
    assert all(reduce_binary(r, basis) == 0 for r in final[:-2])
    assert reduce_binary(final[-2] ^ initial[-1], basis) == 0
    assert reduce_binary(final[-1] ^ initial[-2], basis) == 0
    assert len(unitaries) == 1+2*len(outer)+7*(2*(1+len(encode))+1)
    print(f"r=1, N_slot={n}, sequential seed depth={len(encode)+1}, "
          f"conversion CNOTs={len(outer)}, slots={len(unitaries)}")
    print(f"Checked {len(unitaries)+1} boundaries including the closing copy.")
    print(f"Slots with 0, 1, 2 erased inner blocks: {erased_counts}.")
    print("Erasure syndrome ranks, both incident layer intersections, "
          "and the weight-three coordinate Z passed.")
    print("No nontrivial logical on any two native parts at r=1. "
          "Together with the Z triple, every partition has distance 3.")
    print("Every weight-1 or weight-2 Pauli is detected or trivial. "
          "Closing logical X and Z are exchanged modulo phase and checks.")


def grids():
    cases = 0
    for R, t in product((1, 2, 3), range(2, 10)):
        for length in range(5*t*R, 7*t*R):
            intervals = [t*R]*(length//(t*R))
            intervals[-1] += length % (t*R)
            occupied = set()
            for j in range(t):
                pos = 0
                marked = []
                for h in intervals:
                    marked.extend(range(pos+j*R, pos+(j+1)*R))
                    pos += h
                assert not (occupied & set(marked))
                occupied.update(marked)
                gaps = [b-a-1 for a, b in zip(marked, marked[1:])]
                ends = [marked[0], length-marked[-1]-1]
                assert max(gaps + ends + [sum(ends)]) <= 2*t*R
            cases += 1
    print(f"{cases} wall layouts checked on open and periodic axes.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run Python with assertions enabled.")
    seed_checks(3)
    seed_checks(4)
    print("Both seed codes, kernel and triple occupations passed.")
    path_check()
    grids()
