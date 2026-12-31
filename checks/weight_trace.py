"""Exact one-cycle logical weights for Fig. 2. Python 3, standard library.

Run from the paper root with python3 -B checks/weight_trace.py --audit.
The gate ordering is shared with checks/finite_checks.py. No noise is sampled.
"""
from pathlib import Path
from itertools import product
import sys
import csv
from finite_checks import circuit, complete, forms, weight


def cosets(h):
    """All representatives of an encoded X or Z in its own CSS sector."""
    a = forms(h)
    size = (1 << h) - 1
    xs = [(1 << size) - 1 ^ v for v in a]
    zs = [v for v in range(1 << size) if weight(v) % 2 and
          all(weight(v & a[1 << i]) % 2 == 0 for i in range(h))]
    return xs, zs


def through(masks, c, t):
    return [v ^ (((v >> c) & 1) << t) for v in masks]


def histories(path, costx=1, costz=1, audit=False):
    """Propagate both seed sectors. For a mixed Pauli Y costs as much as X.

    Active physical wires use X=Y=Z=1. In an intact inner block X=Y=7
    and Z=3. The minimum is attained in the pure sector. Optional audit
    checks all 2^14 representatives in each coset at every CNOT boundary.
    """
    xs, zs = cosets(4)
    xstab, zstab = forms(4), [v ^ zs[0] for v in zs]
    cx, cz = [], []
    for op in [None] + path:
        if op is not None:
            c, t = op
            xs, xstab = through(xs,c,t), through(xstab,c,t)
            zs, zstab = through(zs,t,c), through(zstab,t,c)
        cx.append(costx * min(map(weight, xs)))
        cz.append(costz * min(map(weight, zs)))
        if audit:
            def value(x, z):
                return costx * weight(x) + costz * weight(z & ~x)
            assert len(xs)*len(zstab) == len(xstab)*len(zs) == 2**14
            assert cx[-1] == min(value(x,z) for x,z in product(xs,zstab))
            assert cz[-1] == min(value(x,z) for x,z in product(xstab,zs))
    return cx, cz


def weights(audit):
    """Trace the occupied slot only. The other slot factors can be identity."""
    f, g = forms(4), forms(3)
    ac = [f[1 << i] for i in range(4)]
    bc = [g[1 << i] for i in range(3)] + [1 << 7]
    to_coordinates = circuit(complete(ac + [32767]))[::-1]
    convert = to_coordinates + circuit(complete(bc + [127]))
    encoder = circuit(complete([32767] + ac))
    a, b, j = len(convert), 1+len(encoder), 1+len(to_coordinates)
    outx, outz = histories(convert, 7, 3, audit)
    assert outz[0] == 9 and outz[-1] == 9 and outz[j-1] == 3
    assert outx[0] == 49 and outx[-1] == 21 and outx[j-1] == 7
    # H on four ancillary wires at the end of decoding, H on the data,
    # then the ancillary H layer of re-encoding all preserve support.
    x, z = histories(encoder[::-1], audit=audit)
    assert x[-1] == z[-1] == 1
    active = z + [1,1,1] + x[-2::-1]
    assert len(active) == 2*b+2 and (active[0],active[-1]) == (3,7)
    sx, sz = cosets(3)
    xst = forms(3)
    assert len(sx) == len(sz) == 8
    trace = [outz[0]] + outz
    for pos in range(7):
        for u, act in enumerate(active):
            costs = [7]*pos + [act] + [3]*(6-pos)
            # In the Steane frame, a Z at a completed position is an X.
            best = min(sum(v for i,v in enumerate(costs) if p >> i & 1)
                       for p in sz)
            if audit:
                # Check mixed outer representatives as well. On the active
                # block compute Y from the full seed coset at this boundary.
                actual = min(sum(raw[(vx >> i & 1) + 2*(vz >> i & 1)]
                                 for i,raw in enumerate(tables(pos, u)))
                             for vx, vz in product(xst, sz))
                assert best == actual
            if u:
                trace.append(best)
            else:
                assert best == trace[-1]
    assert trace[-1] == outx[-1]
    trace.extend(outx[-2::-1])
    L = 1+2*a+7*(2*b+1)
    assert len(trace) == L+1 and min(trace) == trace[j] == 3
    assert (trace[0],trace[-1]) == (9,49)
    assert all(max(v,w) <= 2*min(v,w) for v,w in zip(trace,trace[1:]))
    return trace, a, b, j


def full_rotation_costs():
    """Independent audit by a binary Pauli tableau for all active prefixes."""
    f = forms(4)
    enc = circuit(complete([32767]+[f[1 << i] for i in range(4)]))
    # A layer below is a pair (CNOT, Hadamard mask).
    dec = [((i,j),0) for i,j in enc[::-1]] + [(None,30)]
    path = dec + [(None,1)] + dec[::-1]
    xs, zs = cosets(4)
    xi, zi = forms(4), [q ^ zs[0] for q in zs]
    ans = [[0] for _ in range(len(path)+1)]
    for xx, zz in [(xs,zi),(xi,zs),(xs,zs)]:
        reps = list(product(xx,zz))
        for row, (gate, mask) in zip(ans, [(None,0)] + path):
            if gate is not None:
                c,t = gate
                reps = [(x ^ (((x >> c)&1) << t), z ^ (((z >> t)&1) << c))
                        for x,z in reps]
            elif mask:
                reps = [(x ^ ((x^z)&mask),z ^ ((x^z)&mask)) for x,z in reps]
            row.append(min(weight(x|z) for x,z in reps))
    assert ans[0] == [0,7,3,7] and ans[-1] == [0,3,7,7]
    return ans


def tables(pos,u):
    return [[0,3,7,7]]*pos + [all_costs[u]] + [[0,7,3,7]]*(6-pos)


def points(trace):
    """Only omit strictly interior points on horizontal runs."""
    return " ".join("(%d,%d)" % (t, v) for t, v in enumerate(trace)
                    if t in (0,len(trace)-1) or not trace[t-1]==v==trace[t+1])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled.")
    audit = "--audit" in sys.argv
    if audit:
        all_costs = full_rotation_costs()
    y, a, b, j = weights(audit)
    L = len(y)-1
    print("a, b, j, L, first, coordinate, last, audit:", a,b,j,L,y[0],y[j],y[-1],audit)
    print("Initial steps:", [(i,y[i]) for i in range(1,a+2) if y[i]!=y[i-1]])
    print("Last steps:", [(i,y[i]) for i in range(L-a,L+1) if y[i]!=y[i-1]])
    print("Last 41:", y[-41:])
    print("First 7 active intervals:",[(a+1+i*(2*b+1),y[a+1+i*(2*b+1)]) for i in range(8)])
    root = Path(__file__).resolve().parents[1]
    with (root/"checks"/"weights.csv").open("w", newline="") as f:
        output = csv.writer(f,lineterminator="\n")
        output.writerow(["shift","minimum_weight"])
        output.writerows(enumerate(y))
    src = "% Generated by checks/weight_trace.py\n"
    src += "\\def\\bepTrace{" + points(y) + "}\n"
    src += "\\def\\bepDetail{" + " ".join("(%d,%d)" % (t, v)
                                           for t,v in enumerate(y[-41:])) + "}\n"
    (root/"figures"/"weights.tex").write_text(src)
