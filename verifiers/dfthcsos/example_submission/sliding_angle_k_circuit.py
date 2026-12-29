"""Sliding XOR-AND synthesis for C45. See the submission README for credits.

Split the address at three low bits. Factor the mixed table into pairs
of high masks with a common output direction. Maintain two overlapping
bases of high functions. Stream the transition by computing two new
high functions and measuring away two old ones per output product.
"""

import argparse
import contextlib
import hashlib
import json
import shutil
from concurrent.futures import ProcessPoolExecutor
from functools import reduce
from itertools import chain
from operator import xor
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory

import numpy as np

import kickmix as km

from .angle_k_reference_circuit import (
    SELECTION_REGISTER,
    batch_deltas,
    load_angle_words,
    word_register,
    write_kmx_family,
)
from .paired_anf_angle_k_circuit import _cached_monomials
from .shared_product_angle_k_circuit import _independent_columns


def bits(x):
    while x:
        yield (x & -x).bit_length() - 1
        x &= x - 1


def linear(fs, mask):
    return reduce(xor, (fs[i] for i in bits(mask)), 0)


def packed(xs):
    return sum(int(x) << i for i, x in enumerate(xs))


class Echelon:
    def __init__(self, fs=()):
        self.d = {}
        for i, f in enumerate(fs):
            self.add(f, 1 << i)

    def reduce(self, v, mask=0):
        while v:
            r = self.d.get(v.bit_length())
            if r is None:
                break
            v ^= r[0]
            mask ^= r[1]
        return v, mask

    def add(self, v, mask=0):
        v, m = self.reduce(v, mask)
        if v:
            self.d[v.bit_length()] = (v, m)
        return bool(v)

    def solve(self, v):
        z, m = self.reduce(v)
        if z:
            raise ValueError("not in span")
        return m

    def __len__(self):
        return len(self.d)

    def null(self, n):
        # solve pivot bits from low to high
        pivots = sorted(self.d)
        ans = []
        for i in range(1, n + 1):
            if i in self.d:
                continue
            v = 1 << (i - 1)
            for j in pivots:
                if j > i and (self.d[j][0] & v).bit_count() % 2:
                    v |= 1 << (j - 1)
            ans.append(v)
        return ans

    def residue(self, v):
        missing = 0
        while v:
            v, _ = self.reduce(v)
            if v:
                b = 1 << (v.bit_length() - 1)
                missing ^= b
                v ^= b
        return missing


def paired_terms(F, rows, D, pairs):
    """Express the mixed rows in a saved list of (g, h, v) product pairs.

    An independent list spanning the row space suffices. Echelon.solve
    raises ValueError if any row is outside the span.
    """
    w = len(D)
    span = Echelon()
    for g, h, v in pairs:
        for mask in (g, h):
            if not span.add(outer(mask, v, w), 1 << len(span)):
                raise ValueError("dependent product pairs")
    tags = [span.solve(row) for row in rows]
    masks = [packed((t >> i) & 1 for t in tags) for i in range(len(span))]
    return F, [
        (masks[2 * i], masks[2 * i + 1], g, h, linear(D, v))
        for i, (g, h, v) in enumerate(pairs)
    ]


def outer(g, v, w):
    return sum(v << (i * w) for i in bits(g))


def decompose_pre(F, rows, D, rng, c=16):
    w = len(D)
    n = 7 * w
    perp = Echelon(rows).null(n)
    if len(perp) < c:
        raise ValueError("insufficient codimension")
    z = []
    echelon = Echelon()
    while len(z) < c:
        a = linear(perp, rng.getrandbits(len(perp)))
        if echelon.add(a):
            z.append(a)
    # v solves z[(g | h) v]=0
    lowmask = (1 << w) - 1
    columns = [[r >> (w * i) & lowmask for r in z] for i in range(7)]
    contractions = [[0] * c]
    for col in columns:
        contractions.extend([[a ^ b for a, b in zip(x, col)] for x in contractions[:]])
    # only one basis per plane: smallest and second-smallest nonzero vectors
    planes = []
    for g in range(1, 128):
        for h in range(g + 1, 128):
            if h > g ^ h:
                continue
            ns = Echelon(contractions[g] + contractions[h]).null(w)
            for mask in range(1, 1 << len(ns)):
                v = linear(ns, mask)
                planes.append((g, h, v))
    rng.shuffle(planes)
    span = Echelon()
    pairs = []
    for g, h, v in planes:
        a, b = outer(g, v, w), outer(h, v, w)
        t, m = span.reduce(a, 1 << len(span))
        if not t:
            continue
        span.d[t.bit_length()] = (t, m)
        if not span.add(b, 1 << len(span)):
            del span.d[t.bit_length()]
            continue
        pairs.append((g, h, linear(D, v)))
        if len(span) == n - c:
            break
    if len(span) != n - c:
        raise RuntimeError((len(span), n - c, len(planes)))
    tags = [span.solve(row) for row in rows]
    masks = [packed((t >> i) & 1 for t in tags) for i in range(len(span))]
    return F, [
        (masks[2 * i], masks[2 * i + 1], g, h, v) for i, (g, h, v) in enumerate(pairs)
    ]


H = 153
ONES = (1 << H) - 1
Aff = [ONES] + [packed((j >> i) & 1 for j in range(H)) for i in range(8)]


def random_basis(needed, count, rng):
    # Build count additional random ANDs independent in quotient by needed.
    fs = Aff.copy()
    eqs = Echelon(fs + needed)
    if len(eqs) < len(fs) + len(needed):
        raise ValueError("dependent early")
    rows = []
    while len(rows) < count:
        a = rng.getrandbits(len(fs) - 1) << 1
        b = rng.getrandbits(len(fs) - 1) << 1
        x = linear(fs, a) & linear(fs, b)
        if eqs.add(x):
            rows.append((a, b, 0))
            fs.append(x)
    return fs, rows


def closure_grow(source, base):
    """Find terminal schedule W by increasing quadratic closure."""
    eq = Echelon(base)
    full = Echelon(source)
    fs = base.copy()
    if len(full) != len(source) or any(full.reduce(f)[0] for f in fs):
        return None
    cs = Echelon()
    j = 1
    while j < len(fs) and len(fs) < len(source):
        for i in range(1, j):
            t = fs[i] & fs[j]
            z, k = cs.reduce(full.residue(t), t)
            if z:
                cs.add(z, k)
            elif eq.add(k):
                fs.append(k)
        j += 1
    if len(fs) == len(source):
        return fs


def seed(early, late, rng, k=6, initial_dim=87):
    for it in range(1000):
        fs, rows = random_basis(early, initial_dim - len(Aff) - len(early), rng)
        core = fs[: 9 + k]
        # Closure only changes the basis of span(core, late). Reject
        # insufficient combined spans before building quadratic products.
        if len(Echelon(fs + early + late)) != H:
            continue
        w = closure_grow(core + late, core)
        if w is not None:
            return fs, rows, w
    raise RuntimeError("failed closure")


def synth_early(fs, rows, early, rng, hints, search_control=None):
    """Grow the initial cache inside span(fs, early).

    Fix the first control x. In the quotient by the desired cache, the
    equation x*y = 0 is linear in y. An independent product adds one
    dimension. Optional previously found x values avoid a large search
    at low dimension. Each is solved and checked again here.
    """
    hints = iter(hints)
    e = Echelon(fs + early)
    desired_dim = len(fs) + len(early)
    assert len(e) == desired_dim
    q = Echelon(fs)
    matrix = [[e.residue(a & b) for a in fs] for b in fs]
    counts = []
    while len(fs) < desired_dim:
        tries = 0
        while True:
            tries += 1
            if tries > 100000:
                raise RuntimeError("early basis search exhausted")
            x = next(hints, None)
            if x is None:
                x = (
                    search_control(matrix, rng)
                    if search_control is not None
                    else rng.getrandbits(len(fs) - 1) << 1
                )
            else:
                rng.getrandbits(64)  # match seed consumed by the accelerated search
            if not x:
                continue
            pivot = x.bit_length() - 1
            cols = [0] * len(fs)
            for i in bits(x):
                cols = [a ^ b for a, b in zip(cols, matrix[i])]
            span = Echelon()
            y = 0
            for j in range(1, len(fs)):
                if j == pivot:
                    continue
                s, t = span.reduce(cols[j], 1 << j)
                if s:
                    span.d[s.bit_length()] = (s, t)
                else:
                    value = linear(fs, x) & linear(fs, t)
                    if q.add(value):
                        y = t
                        break
            if y:
                break
        counts.append(tries)
        vals = [e.residue(a & value) for a in fs]
        matrix.append(vals + [0])
        for j, n in enumerate(vals):
            matrix[j].append(n)
        rows.append((x, y, 0))
        fs.append(value)
    assert all(q.reduce(f)[0] == 0 for f in early)
    return counts


def split_terms(terms, e, f, m=64):
    # Early, independent extra, middle, late
    masks = list(chain.from_iterable(t[:2] for t in terms))
    return masks[:e], masks[e : -m - f], masks[-m - f : -f], masks[-f:]


def overlap(ub, wb, mid):
    t = Echelon(ub)
    both = []
    for i, f in enumerate(wb):
        if not t.add(f, 1 << (i + len(ub))):
            tag = t.solve(f)
            both.append(linear(ub, tag & ((1 << len(ub)) - 1)))
    assert len(t) == 153
    u = []
    w = []
    for x in mid:
        z = t.solve(x)
        left = linear(ub, z & ((1 << len(ub)) - 1))
        u.append(left)
        w.append(left ^ x)
    return both, u, w


def splitlow4(delta):
    """Remove the low-four-only output components before low-three synthesis."""
    F = np.zeros((153, 8, 35), np.uint8)
    F.reshape(-1, 35)[: len(delta)] = ((delta[:, :, None] >> np.arange(7)) & 1).reshape(
        len(delta), 35
    )
    t = F ^ F[:, :1] ^ F[:1, :] ^ F[:1, :1]
    t[-1, 3:] = 0
    u = t[:, 1:].copy()
    t[1::2] ^= t[1:2].copy()
    v = t[:, 1:].copy()
    b, D = _independent_columns(v.reshape(-1, 35))

    rem = u ^ (u[:, :, b] @ D % 2)
    assert not rem[::2].any()
    assert np.all(rem[1::2] == rem[1])
    return (
        F,
        [packed(row.ravel()) for row in u[:, :, b]],
        [packed(r) for r in D],
        rem[1],
    )


def mon(g):
    a = g << 1
    for b in [1, 2, 4]:
        for j in range(8):
            if j & b:
                a ^= (a >> (j ^ b) & 1) << j
    return a >> 1


def finish(fs, candidates):
    eq = Echelon(fs)
    out = fs.copy()
    for f in candidates:
        if eq.add(f):
            out.append(f)
    return out


def synth_one(fs, target, rng):
    for _ in range(512):
        x = rng.getrandbits(len(fs) - 1) << 1
        a = linear(fs, x)
        eq = Echelon(fs + [a & b for b in fs])
        t, s = eq.reduce(target)
        if not t:
            return x, s >> len(fs), s & ((1 << len(fs)) - 1)
    raise RuntimeError("cannot build new function")


def reframe(fs, to, *, compact=False):
    """Synthesize a CNOT basis change with the affine input wires fixed."""
    assert len(fs) == len(to) and fs[:9] == to[:9] == Aff
    basis = Echelon(fs)
    matrix = [basis.solve(f) for f in to]

    def eliminate(order):
        rows = matrix.copy()
        changes = []
        remaining = set(range(9, len(rows)))

        def add(src, dest):
            rows[dest] ^= rows[src]
            changes.append((src, dest))

        for i in order:
            if not rows[i] >> i & 1:
                j = next(j for j in sorted(remaining) if rows[j] >> i & 1)
                add(j, i)
            for j in range(9, len(rows)):
                if i != j and rows[j] >> i & 1:
                    add(i, j)
            remaining.discard(i)
        assert all(x == 1 << i for i, x in enumerate(rows))
        return changes[::-1]

    forward = eliminate(range(len(matrix)))
    if not compact:
        return forward
    nonlinear = list(range(9, len(matrix)))
    affine = list(range(9))
    return min(
        (forward, eliminate(nonlinear + affine), eliminate(nonlinear[::-1] + affine)),
        key=len,
    )


def quadratic(fs, v):
    e = Echelon(fs)
    terms = [(0, i) for i in range(len(fs))]
    for j in range(1, len(fs)):
        for i in range(1, j):
            e.add(fs[i] & fs[j], 1 << len(terms))
            terms.append((i, j))
        t, m = e.reduce(v)
        if not t:
            return [terms[i] for i in bits(m)]
    raise ValueError("quadratic erasure failed")


def compact_quadratic(fs, value):
    """Try several elimination orders and retain the shortest correction."""
    best = quadratic(fs, value)
    for order in (
        list(range(1, len(fs)))[::-1],
        list(range(1, len(fs), 2)) + list(range(2, len(fs), 2)),
    ):
        basis = Echelon(fs)
        terms = [(0, i) for i in range(len(fs))]
        for j, right in enumerate(order):
            for left in order[:j]:
                product = fs[left] & fs[right]
                if basis.add(product, 1 << len(terms)):
                    terms.append((left, right))
            rest, tag = basis.reduce(value)
            if not rest:
                if tag.bit_count() < len(best):
                    best = [terms[i] for i in bits(tag)]
                break
    return best


def sparse_quadratic(fs, value):
    """Use identities among live-wire products to shorten an HMR correction."""
    basis = Echelon(fs)
    terms = [(0, i) for i in range(len(fs))]
    identities = []
    # Small groups are sufficient to span the high-address truth tables.
    # Bound the work even when a correction needs an unusually late wire.
    stop = min(len(fs), 24)
    for right in range(1, stop):
        for left in range(1, right):
            tag = 1 << len(terms)
            terms.append((left, right))
            remainder, relation = basis.reduce(fs[left] & fs[right], tag)
            if remainder:
                basis.add(remainder, relation)
            else:
                identities.append(relation)
    remainder, tag = basis.reduce(value)
    fallback = compact_quadratic(fs, value)
    if remainder:
        return fallback
    for _ in range(3):
        before = tag.bit_count()
        for identity in identities:
            candidate = tag ^ identity
            if candidate.bit_count() < tag.bit_count():
                tag = candidate
        if tag.bit_count() == before:
            break
    if tag.bit_count() < len(fallback):
        return [terms[i] for i in bits(tag)]
    return fallback


def compact_controls(x, y):
    """Pick an equivalent pivot order with the fewest parity updates."""
    candidates = []
    for a, b in ((x, y), (y, x)):
        for i in bits(a & ~1):
            reduced = b ^ (a ^ (1 << i)) if b >> i & 1 else b
            remaining = reduced & ~1 & ~(1 << i)
            if remaining:
                j = (remaining & -remaining).bit_length() - 1
                candidates.append(
                    (a.bit_count() + reduced.bit_count(), i, j, a, reduced)
                )
    _, i, j, a, b = min(candidates)
    return i, j, a, b


class Emit:
    def __init__(self, address_cnots=(), compact=False):
        b = self.b = km.CircuitBuilder()
        sel = b.create_quantum_register(11, SELECTION_REGISTER)
        self.address_cnots = address_cnots
        self.compact = compact
        self.sel = sel
        for i, j in address_cnots:
            b.cx(sel[i], sel[j])
        self.target = [
            q for i in range(5) for q in b.create_quantum_register(7, word_register(i))
        ]
        self.spare = list(b.alloc_qubits(78))
        self.q = [True] + list(sel[3:])
        self.fs = Aff.copy()
        self.low_context = _cached_monomials(b, sel[:3], 8)
        self.low = self.low_context.__enter__()

    def end(self):
        assert self.fs == Aff and len(self.spare) == 78
        self.low_context.__exit__(None, None, None)
        self.b.free(self.spare)
        for i, j in reversed(self.address_cnots):
            self.b.cx(self.sel[i], self.sel[j])
        return self.b.finish_circuit()

    @contextlib.contextmanager
    def controls(self, x, y):
        def pivot(x):
            return (x & -x).bit_length() - 1

        controls = self.q + [self.low[m] for m in range(1, 8)]
        if self.compact:
            i, j, x, y = compact_controls(x, y)
        else:
            i = pivot(x & ~1)
            assert i > 0
            if y >> i & 1:
                y ^= x ^ (1 << i)
            j = pivot(y & ~1 & ~(1 << i))
            assert j > 0

        def parity(mask, t):
            qs = [controls[a] for a in bits(mask & ~(1 << t))]
            if qs:
                self.b.cx(qs, controls[t])

        parity(x, i)
        parity(y, j)
        yield controls[i], controls[j]
        parity(y, j)
        parity(x, i)

    def append(self, abc):
        a, b, c = abc
        f = (linear(self.fs, a) & linear(self.fs, b)) ^ linear(self.fs, c)
        q = self.spare.pop()
        with self.controls(a, b) as (x, y):
            self.b.ccx(x, y, q)
        if c:
            self.b.cx([self.q[j] for j in bits(c)], q)
        self.q.append(q)
        self.fs.append(f)

    def append_f(self, f, rng):
        self.append(synth_one(self.fs, f, rng))
        assert self.fs[-1] == f

    def erase(self, f):
        i = self.fs.index(f)
        assert i >= 9
        self.fs.pop(i)
        q = self.q.pop(i)
        if self.compact in ("sparse", "reframe"):
            pairs = sparse_quadratic(self.fs, f)
        elif self.compact:
            pairs = compact_quadratic(self.fs, f)
        else:
            pairs = quadratic(self.fs, f)
        b = self.b
        bit = b.alloc_bits(1)
        b.hmr(q, bit[0])
        for i, j in pairs:
            b.ccz(bit[0], self.q[i], self.q[j])
        b.free(bit)
        self.spare.append(q)

    def basis(self, to):
        for i, j in reframe(self.fs, to, compact=self.compact == "reframe"):
            self.b.cx(self.q[i], self.q[j])
            self.fs[j] ^= self.fs[i]
        assert self.fs == to

    def output(self, term):
        a, b, g, h, v = term
        eq = Echelon(self.fs)
        x = eq.solve(a) ^ (mon(h) << len(self.fs))
        y = eq.solve(b) ^ (mon(g) << len(self.fs))
        outs = [self.target[i] for i in bits(v)]
        with self.controls(x, y) as (xx, yy):
            if len(outs) > 1:
                self.b.cx(outs[0], outs[1:])
            self.b.ccx(xx, yy, outs[0])
            if len(outs) > 1:
                self.b.cx(outs[0], outs[1:])

    def correct(self, rows):
        if self.compact != "reframe":
            for q, mask in zip(self.target, rows):
                if mask:
                    self.b.cx([self.q[i] for i in bits(mask)], q)
            return

        # Apply the constant column separately. For each four-wire block,
        # reuse a temporarily computed parity across all its destinations.
        for q, mask in zip(self.target, rows):
            if mask & 1:
                self.b.x(q)
        for start in range(1, len(self.q), 4):
            controls = self.q[start : start + 4]
            groups = {}
            for q, mask in zip(self.target, rows):
                local = (mask >> start) & ((1 << len(controls)) - 1)
                if local:
                    groups.setdefault(local, []).append(q)
            for key, targets in groups.items():
                head, *rest = [controls[i] for i in bits(key)]
                if len(targets) > 2 and rest:
                    self.b.cx(rest, head)
                    self.b.cx(head, targets)
                    self.b.cx(rest, head)
                else:
                    for source in (head, *rest):
                        self.b.cx(source, targets)


def corrections(F, terms, start, final):
    low = [packed(row[1:] ^ row[:1]) for row in F[0].T]
    high = [packed(col) for col in F[:, 0].T]
    for a, b, g, h, v in terms:
        for i in bits(v):
            high[i] ^= a & b
            low[i] ^= g & h
    eq = Echelon(start + final)
    tags = [eq.solve(v) for v in high]
    return (
        low,
        [m & ((1 << len(start)) - 1) for m in tags],
        [m >> len(start) for m in tags],
    )


def generate(
    delta,
    e=32,
    k=6,
    seedval=11000,
    hints=(),
    address_cnots=(),
    compact=False,
    search_control=None,
    initial_dim=87,
    pairs=None,
):
    """Generate one slot for the C45 rank structure, with e early masks."""
    if delta.shape != (1219, 5) or np.any((delta < 0) | (delta >= 128)):
        raise ValueError("expected 1,219 rows of five 7-bit words")
    if address_cnots:
        # Relabel the low four address bits by a linear map. It must fix the
        # three addresses of the last partial block and stay inside blocks.
        moved = np.arange(len(delta))
        for i, j in address_cnots:
            if i == j or not {i, j} <= {0, 1, 2, 3}:
                raise ValueError("address CNOTs must act on the low four bits")
            moved ^= ((moved >> i) & 1) << j
        if not np.array_equal(np.sort(moved), np.arange(len(delta))):
            raise ValueError("address CNOTs leave the valid address range")
        relabeled = np.empty_like(delta)
        relabeled[moved] = delta
        delta = relabeled
    rng = Random(seedval)
    F, rows, D, rem = splitlow4(delta)
    # Leave two physical qubits available for the two new masks in a
    # transition. An 85-dimensional start can use the entire complement
    # of the final basis, without two startup erasures.
    if initial_dim not in (85, 87):
        raise ValueError("expected initial basis dimension 85 or 87")
    transition_dim = 85
    final_dim = 87
    middle_count = H - final_dim - (initial_dim - transition_dim)
    tail_count = final_dim - len(Aff) - k
    c = {30: 16, 24: 14, 23: 9}[len(D)]
    if len(D) < 30:
        e = 7 * len(D) - c - middle_count - tail_count
    if pairs is None:
        F, terms = decompose_pre(F, rows, D, rng, c)
    else:
        F, terms = paired_terms(F, rows, D, pairs)
        rng.shuffle(terms)
    # rank one extras encoded with x3 high function
    rb = Echelon()
    low = []
    col = []
    for i, x in enumerate(rem):
        v = packed(x)
        f, tag = rb.reduce(v)
        if f:
            tag = 1 << len(rb)
            rb.add(v, tag)
            col.append(v)
            low.append(0)
        for j in bits(tag):
            low[j] |= 1 << i
    residual = [(Aff[1], 0, g, 1 if g != 1 else 2, v) for g, v in zip(low, col)]
    for _ in range(100):
        early, extra, mid, late = split_terms(terms, e, tail_count, middle_count)
        fs, rows, wb = seed(early, late, rng, k=k, initial_dim=initial_dim)
        both, u, w = overlap(fs + early, wb, mid)
        if len(Echelon(both + u)) == len(Echelon(both + w)) == transition_dim:
            break
        rng.shuffle(terms)
    else:
        raise RuntimeError("cannot align")
    synth_early(fs, rows, early, rng, hints, search_control)
    _, left, right = overlap(fs, wb, extra)

    def split(masks):
        return [
            (masks[i], masks[i + 1], *terms[(e + i) // 2][2:])
            for i in range(0, len(extra), 2)
        ]

    terms = (
        terms[: e // 2]
        + residual
        + split(left)
        + terms[(e + len(extra)) // 2 :]
        + split(right)
    )
    low, first, last = corrections(F, terms, fs, wb)
    em = Emit(address_cnots, compact)
    for abc in rows:
        em.append(abc)
    assert em.fs == fs
    for q, g in zip(em.target, low):
        controls = [em.low[i + 1] for i in bits(mon(g))]
        if controls:
            em.b.cx(controls, q)
    em.correct(first)
    it = iter(terms)
    for _ in range((e + len(extra)) // 2 + len(residual)):
        em.output(next(it))
    init = finish(both + u, fs)
    em.basis(init)
    for f in init[transition_dim:]:
        em.erase(f)
    for i in range(0, len(mid), 2):
        em.append_f(w[i], rng)
        em.append_f(w[i + 1], rng)
        em.output(next(it))
        em.erase(u[i])
        em.erase(u[i + 1])
    for f in finish(em.fs, wb)[transition_dim:]:
        em.append_f(f, rng)
    em.basis(wb)
    for term in it:
        em.output(term)
    em.correct(last)
    while len(em.fs) > 9:
        em.erase(em.fs[-1])
    return em.end()


# First-control masks found locally for the first 14 constrained ANDs.
EARLY = {
    0: (
        0xC3E193EC594,
        0x69468E7CE10C,
        0xCDB9C05FC7AE,
        0x313BBDF803CCE,
        0x6EAA8536337B4,
        0x995E6D3B58F14,
        0x1BAEBFA7D3FF6E,
        0x3EE618E4FEB9F6,
        0x6027686681EEFC,
        0x56DA4205A045C8,
        0x13508956B866606,
        0x2F9EAB73214586,
        0x17954AA38731DC8,
        0xEFD638BD7DE4D14,
    ),
    1: (
        0x414B353FA0D0,
        0xFBA220538E2E,
        0x189D273759132,
        0x34FD7DECECDD4,
        0x3C61BB6D10648,
        0xBE26D3DF32300,
        0x1A13787DC2103E,
        0x29EA86ACB36BA0,
        0x20DF772D435EF6,
        0x691A0AE9E55D4C,
        0x10F933E9C9CF1BA,
        0x242680C4B2EE4B8,
        0x11C37590CB21D78,
        0xB6F772B8E24A424,
    ),
    5: (
        0x416E4A1B77DA,
        0xCC5F66B8E7D0,
        0x17FA2B4D0077C,
        0x546B56899B3E,
        0x571B4CEE628FA,
        0x6098177840CDE,
        0x1F5B95666A4376,
        0x703A31827447C,
        0x19AD6B41498114,
        0x46D5F8F72ACA06,
        0x31855835869B16,
        0x37D25A27432DF3A,
        0x1ABD7F485D31DF4,
        0xFBB5AE98A008F36,
    ),
    7: (
        0x1BD688D9B7C4,
        0x789EB11D47DC,
        0x4584C52802C2,
        0x2CFA19AB92034,
        0x5D95F766EF0C6,
        0x2A1B5DD26D44,
        0x1B4BE16E9BCE3E,
        0x37514A579FEA68,
        0x9A3EB1A494D54,
        0xC5F150DE1EFD96,
        0x1E3D6C842FFDA28,
        0x18BCA118BA1943E,
        0x79B9B6C1AFC6D7E,
        0x4ACE67489C1A71A,
    ),
    11: (
        0x4D176E4A8F0C,
        0x871425A86240,
        0x135DD81E55B68,
        0x20D95DD899642,
        0x1FB5CA467D7B8,
        0x411886D62C242,
        0x4D39B6FD261A,
        0x2DCFDB134766FA,
        0x2C5FECB6209208,
        0x46478DA9161578,
        0x1BDBAF1B989B122,
        0x1B6EC1EFAB62756,
        0xF381AF74C474BC,
        0xB21F3074FDAA5E4,
    ),
}


def generate_depth_preserving(delta, **kwargs):
    """Minimize instructions among emitters at or below baseline depth."""
    baseline = generate(delta, **kwargs)
    depth = baseline.reaction_depth()
    best = baseline
    for mode in (True, "sparse", "reframe"):
        candidate = generate(delta, compact=mode, **kwargs)
        if candidate.reaction_depth() <= depth and len(candidate) < len(best):
            best = candidate
    return best


SWAP23 = ((2, 3), (3, 2), (2, 3))


def build_slot(path, delta, preserve_depth, options):
    """Generate and prove one slot, then save it for the parent process."""
    from ..prove_angle_xor import prove_slot

    c = (generate_depth_preserving if preserve_depth else generate)(delta, **options)
    if c.num_qubits > 128:
        raise ValueError("circuit exceeds 128 qubits")
    prove_slot(c, delta)
    c.to_file(str(path))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("factorization", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument(
        "--public-zero", type=Path, help="Apache-2.0 hybrid-round slot 0"
    )
    parser.add_argument(
        "--compact-clifford",
        action="store_true",
        help="reduce emitted parity updates and HMR corrections",
    )
    parser.add_argument(
        "--sparse-phase",
        action="store_true",
        help="also search for shorter phase corrections using GF(2) identities",
    )
    parser.add_argument(
        "--preserve-depth",
        action="store_true",
        help="choose the shortest emitter without increasing slot reaction depth",
    )
    parser.add_argument(
        "--compact-reframe",
        action="store_true",
        help="also minimize the CNOT basis changes",
    )
    parser.add_argument(
        "--schedule",
        type=Path,
        help="load saved per-slot early masks, core size and search seed",
    )
    parser.add_argument("--workers", type=int, choices=(1, 2, 3), default=1)
    args = parser.parse_args()
    words = load_angle_words(args.factorization)
    if words.shape != (1219, 75):
        parser.error("expected 1,219 C45 rows and 75 rotations")
    schedules = {}
    if args.schedule:
        with args.schedule.open() as stream:
            spec = json.load(stream)
        words_hash = hashlib.sha256(words.astype("<i8").tobytes()).hexdigest()
        if spec["angle_words_sha256"] != words_hash:
            parser.error("the saved schedule belongs to a different angle table")
        schedules = spec["slots"]
    from ..prove_angle_xor import prove_slot

    deltas = batch_deltas(words, 5)
    compact = (
        "reframe"
        if args.compact_reframe
        else "sparse"
        if args.sparse_phase
        else args.compact_clifford
    )
    circuits = []
    with (
        TemporaryDirectory() as tmp,
        ProcessPoolExecutor(max_workers=args.workers) as pool,
    ):
        jobs = {}
        for i, delta in enumerate(deltas):
            if i == 0 and args.public_zero:
                continue
            options = {"e": 40, "hints": EARLY.get(i, ()), "address_cnots": SWAP23 if i == 12 else ()}
            if str(i) in schedules:
                slot = schedules[str(i)]
                options.update(
                    e=slot.get("early_count", 40),
                    k=slot.get("core_count", 6),
                    seedval=slot.get("seed", 11000),
                    hints=slot.get("first_controls", ()),
                    address_cnots=slot.get(
                        "address_cnots", options["address_cnots"]
                    ),
                    initial_dim=slot.get("initial_dimension", 87),
                    pairs=slot.get("pairs"),
                )
            if not args.preserve_depth:
                options["compact"] = compact
            path = Path(tmp) / f"{i}.kmb"
            jobs[i] = (
                path,
                pool.submit(build_slot, path, delta, args.preserve_depth, options),
            )
        for i, delta in enumerate(deltas):
            if i in jobs:
                path, job = jobs[i]
                job.result()
                c = km.Circuit.from_file(str(path))
            else:
                raw = args.public_zero.read_bytes()
                if (
                    hashlib.sha256(raw).hexdigest()
                    != "9c835fd678aecd02b4055638922da1ac2ddd64024981ee3af6bb75d8c0ca459a"
                ):
                    parser.error("incorrect hybrid-round slot 0 hash")
                c = km.Circuit.from_file(str(args.public_zero))
                if c.num_qubits > 128:
                    raise ValueError("circuit exceeds 128 qubits")
                prove_slot(c, delta)
            circuits.append(c)
            print(
                i, c.operation_statistics().num_toffoli_like, c.num_qubits, flush=True
            )
    write_kmx_family(circuits, args.output, format="kmb", overwrite=False)
    shutil.copyfile(args.factorization, args.output / "submission.npz")
    print(
        "Total per pass",
        sum(c.operation_statistics().num_toffoli_like for c in circuits),
    )


if __name__ == "__main__":
    main()
