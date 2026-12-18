#!/usr/bin/env python3
"""Offline exact checks for the winding-bit argument. Run with python3 -I -B."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb
from random import Random

rng = Random(13379)


def require(test, label):
    if not test:
        raise AssertionError(label)


def scalar_bounds():
    # exp(60) < 3^60, exp(x)-1 <= x/(1-x) on [0,1).
    d, beta, h = 64, 5, Q(1, 10**70)
    x = 2 * beta * h * 3**(12*beta)
    lam = d**2 * 2**d * x / (1-x)
    cap = Q(1, 10**12)
    require(0 < x < 1 and 0 < lam <= cap, "nonempty positive field window")
    require(cap/(1-cap) < Q(1, 2), "deletion")
    require(2*10**6*cap/(1-8*cap) < 1, "logarithmic derivative")
    require(2*cap/2**d < Q(1, 2), "imaginary time")
    require(Q(144, 2**9) < 1, "contour decay via exp(1)>2")
    require(Q(144, 3) > 1, "the contour criterion fails at beta=1")
    print("PASS sufficient inequalities and a positive field example at beta=5")


def subset_list(s):
    return [frozenset(t) for k in range(len(s)+1) for t in combinations(s, k)]


def polymer_checks():
    # Direct enumeration via connected components of occupied sites.
    comparisons = 0
    for _ in range(20):
        v = frozenset(range(7))
        adj = {i: {i} for i in v}
        for i, j in combinations(v, 2):
            if rng.randrange(3) == 0:
                adj[i].add(j)
                adj[j].add(i)

        def components(u):
            left = set(u)
            while left:
                c = {left.pop()}
                stack = list(c)
                while stack:
                    new = adj[stack.pop()] & left
                    c.update(new)
                    left.difference_update(new)
                    stack.extend(new)
                yield frozenset(c)

        sub = subset_list(v)
        polymers = [a for a in sub if len(list(components(a))) == 1 and len(a) <= 3]
        neigh = {a: set().union(*(adj[x] for x in a)) for a in polymers}
        weight = {a: Q(rng.choice((-1, 1)), 32**len(a) * 2**len(neigh[a]))
                  for a in polymers}
        for x in v:
            require(sum(abs(weight[a])*2**len(neigh[a]) for a in polymers if x in a)
                    <= Q(1, 2), "local budget")
        wt = {}
        for u in sub:
            value = Q(1)
            for c in components(u):
                value *= weight.get(c, 0)
            wt[u] = value
        z = {u: sum(wt[a] for a in subset_list(u)) for u in sub}
        for u in sub:
            require(z[u] > 0, "positive signed partition")
            for e in u:
                recursion = z[u-{e}] + sum(weight[a]*z[u-neigh[a]] for a in polymers
                                              if e in a and a <= u)
                require(recursion == z[u], "signed partition recurrence")
                require(z[u-{e}] <= 2*z[u] <= 3*z[u-{e}], "ratio")
            for b in subset_list(u):
                require(z[u-b] <= 2**len(b)*z[u], "multiple deletions")
                comparisons += 1
    # A one-site gas with weight -3/4 violates the factor-of-two deletion bound.
    require(1 > 2*(1-Q(3, 4)), "large negative activity control")
    print(f"PASS {comparisons} exact signed-polymer deletion comparisons")


def pauli_history_checks():
    # Small CSS example with two disjoint blocks, each checked by XXXX and ZZZZ.
    # A dictionary represents a sum of X^x Z^z words in the full algebra.
    # From the +1 syndrome, exp(t(E-H)) has integer derivatives at t=0.
    checks = [(15, 0), (0, 15), (240, 0), (0, 240)]
    zero = (0, 0)

    def mul(a, b):
        x, z = a
        y, w = b
        return (x ^ y, z ^ w), (-1)**bin(z & y).count("1")

    def addto(out, k, v):
        n = out.get(k, 0) + v
        if n:
            out[k] = n
        else:
            out.pop(k, None)

    def convolution(p, q):
        out = {}
        for a, i in p.items():
            for b, j in q.items():
                k, sign = mul(a, b)
                addto(out, k, sign*i*j)
        return out

    def returning(a):
        return all(mul(a, c)[1] == mul(c, a)[1] for c in checks)

    def series(sites):
        h = {zero: -4, **{c: 1 for c in checks}}
        for e in sites:
            h[(1 << e, 0)] = 2
            h[(0, 1 << e)] = 3
        p = {zero: 1}
        answer = []
        # Track n! times the Taylor coefficient in the quotient obtained
        # by right action of every stabilizer on the incoming syndrome.
        for _ in range(8):
            ret = {}
            for k, v in p.items():
                if returning(k):
                    addto(ret, k, v)
            answer.append(ret)
            out = convolution(h, p)
            for c in checks:
                temp = {}
                for a, i in out.items():
                    b, sign = mul(a, c)
                    if b < a:
                        a, i = b, sign*i
                    addto(temp, a, i)
                out = temp
            p = out
        return answer

    def shuffled(a, b, n):
        answer = {}
        for i in range(n+1):
            for k, v in convolution(a[i], b[n-i]).items():
                addto(answer, k, comb(n, i)*v)
        return answer

    left = series([0, 1])
    right = series([4, 5])
    whole = series([0, 1, 4, 5])
    for n in range(8):
        require(shuffled(left, right, n) == whole[n], "time-order shuffles")
    require(any(k != zero for k in left[2]), "matrix-valued logical return")
    # Sites in the same block share checks. Dropping this edge loses returns.
    require(shuffled(series([0]), series([1]), 2) != left[2], "shared-check control")
    print("PASS exact projected Pauli histories through order 7 and shared-check control")

def geometry_checks():
    # Dual cubical chains. A face is (lower corner, normal direction).
    L, r = 10240, 10
    axes = range(3)

    def shift(p, i, s=1):
        return tuple((u+s*(a == i)) % L for a, u in enumerate(p))

    def diff(x, y):
        return (x-y+L//2) % L-L//2

    def boundary(faces):
        ans = set()
        for p, n in faces:
            i, j = [a for a in axes if a != n]
            ans ^= {(p, i), (p, j), (shift(p, i), j), (shift(p, j), i)}
        return ans

    def cube(p):
        return {(v, a) for a in axes for v in (p, shift(p, a))}

    def parity(faces):
        return tuple(sum(n == i and all(p[j] == 0 for j in axes if j != n)
                         for p, n in faces) % 2 for i in axes)

    def components(edges):
        inc = {}
        for edge in edges:
            p, i = edge
            for v in (p, shift(p, i)):
                inc.setdefault(v, set()).add(edge)
        require(all(len(a) % 2 == 0 for a in inc.values()), "even degrees")
        while inc:
            stack = [next(iter(inc))]
            vertices, c = set(), set()
            while stack:
                v = stack.pop()
                if v not in inc:
                    continue
                vertices.add(v)
                for p, i in inc.pop(v):
                    c.add((p, i))
                    stack.extend((p, shift(p, i)))
            yield vertices, c

    def fill(edges):
        result = set()
        for vertices, c in components(edges):
            root = min(vertices)
            require(all(abs(diff(v[a], root[a])) <= 8*r for a in axes for v in vertices),
                    "local filling box")
            faces = set()
            chain = c
            # Sweep each transverse edge onto the root plane in this axis.
            for a in axes:
                projected = set()
                for p, i in chain:
                    if i == a:
                        continue
                    while p[a] != root[a]:
                        s = 1 if diff(root[a], p[a]) > 0 else -1
                        q = shift(p, a, s)
                        faces ^= {(p if s == 1 else q, 3-a-i)}
                        p = q
                    projected ^= {(p, i)}
                chain = projected
            require(not chain and boundary(faces) == c, "exact component filling")
            result ^= faces
        return result

    def decode(noise, b):
        # Background coordinate membranes are implicit, with parity b.
        corrected = noise ^ fill(boundary(noise))
        require(not boundary(corrected), "flat output")
        return tuple(i ^ j for i, j in zip(parity(corrected), b))

    controls = 0
    trials = 0
    for _ in range(64):
        anchor = tuple(rng.randrange(-2, 3) % L for _ in axes)
        before = {(anchor, 1), (shift(anchor, 0, 3), 2),
                  (shift(anchor, 1, 51), 0)} ^ cube(shift(anchor, 2, -3))
        require(all(len(c) < r for _, c in components(boundary(before))), "good input")
        # Dense enough to test mergers and components exceeding the input cutoff.
        update = set()
        for _ in range(50):
            site = tuple((v+rng.randrange(-2, 3)) % L for v in anchor)
            update ^= {(site, rng.randrange(3))}
        after = before ^ update
        if any(len(c) >= r for _, c in components(boundary(after))):
            controls += 1
        for b in product((0, 1), repeat=3):
            require(decode(before, b) == b == decode(after, b), "simultaneous winding")
            trials += 1
    require(controls > 0, "input cutoff cannot substitute for output cutoff")
    single = {((0, 0, 0), 0)}
    require(parity(single) != decode(single, (0, 0, 0)), "bare-loop control")
    print(f"PASS {trials} winding trials, {controls} updates past the input cutoff")


def bath_checks():
    def tr(a):
        return list(map(list, zip(*a)))

    def prod(a, b):
        return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]

    def plus(*mats):
        return [[sum(xs) for xs in zip(*rows)] for rows in zip(*mats)]

    count = 0
    wrong = 0
    for n in range(2, 7):
        for _ in range(10):
            d = rng.sample(range(1, 12), n)
            s = [i*i for i in d]
            pairs = list(product(range(n), repeat=2))

            def mat(fun):
                return [[fun(i, j) for j in range(n)] for i in range(n)]

            def diag(v):
                return mat(lambda i, j: v[i] if i == j else 0)

            root = diag(s)
            rho = prod(root, root)
            a = mat(lambda i, j: rng.randint(-3, 3))
            spin = plus(a, tr(a))
            jump = mat(lambda i, j: spin[i][j]*Q(d[i], d[j]))
            loss = prod(tr(jump), jump)
            drift = mat(lambda i, j: -loss[i][j]*Q(s[i], s[i]+s[j]))
            zero = diag([0]*n)
            require(prod(jump, root) == prod(root, tr(jump)), "jump intertwining")
            require(prod(drift, root) == prod(root, tr(drift)), "drift intertwining")
            require(plus(loss, drift, tr(drift)) == zero, "trace preservation")

            def stationary(b):
                return plus(prod(prod(jump, rho), tr(jump)), prod(b, rho), prod(rho, tr(b)))

            require(stationary(drift) == zero, "Gibbs stationary")
            wrong += stationary(tr(drift)) != zero
            for i, j in pairs:
                v = mat(lambda x, y: int((x, y) == (i, j)))
                f = plus(prod(prod(jump, v), tr(jump)), prod(drift, v), prod(v, tr(drift)))
                dual = plus(prod(prod(tr(jump), v), jump), prod(tr(drift), v), prod(v, drift))
                require(mat(lambda x, y: s[i]*s[j]*f[x][y]) == prod(prod(root, dual), root),
                        "detailed balance")
                count += 1
    require(wrong > 0, "wrong coherent sign must be detectable")
    print(f"PASS {count} rational bath matrix units, {wrong} sign reversals detected")


if __name__ == "__main__":
    scalar_bounds()
    polymer_checks()
    pauli_history_checks()
    geometry_checks()
    bath_checks()
