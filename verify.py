"""Exact check of reaction networks with infinitely many positive steady states in one compatibility class.

usage: python verify.py [network.json ...]      (without arguments: all networks in this folder)

For each file the program checks, with whole numbers and fractions only:
 1. every reaction lies on a directed cycle (weakly reversible); it counts complexes c, connected components l and the dimension s of
    the span S of all reaction vectors, and prints the deficiency c - l - s;
 2. the right-hand side f of the mass-action equations satisfies  f_i = M_i1 U_1 + ... + M_ir U_r  as an identity of polynomials, with
    the polynomials U_j and M_ij given in the file.  So every common zero of the U_j is a steady state;
 3. at the given point, which is positive, all U_j are 0, and the gradients of the U_j together with a basis of all conservation laws
    are linearly independent.  They are fewer than the substances.  By the implicit function theorem the common zeros of the U_j in
    the class of the point form a curve (or a surface, ...) near the point: infinitely many positive steady states in one class.
Only the standard library is used.
"""
import json, os, re, sys
from fractions import Fraction as F


class Refused(Exception):
    pass


def unique(pairs):
    """for json: a key that occurs twice is refused, because json would silently use the last value"""
    d = {}
    for key, v in pairs:
        need(key not in d, f"the key {key!r} occurs twice")
        d[key] = v
    return d


def read(text):
    return json.loads(text, object_pairs_hook=unique)


def need(ok, message):
    if not ok:
        raise Refused(message)


def number(v):
    need(isinstance(v, (int, str)) and not isinstance(v, bool), f"not an exact number: {v!r}")
    need(re.fullmatch(r"-?\d+(/[1-9]\d*)?", str(v)) is not None, f"not a whole number or fraction: {v!r}")
    return F(str(v))


def complex_(text, index):
    """'A + 2B' -> exponent vector; '0' is the empty complex"""
    y = [0] * len(index)
    need(isinstance(text, str), f"not a complex: {text!r}")
    if text.strip() == "0":
        return tuple(y)
    for part in text.split("+"):
        m = re.fullmatch(r"\s*([1-9]\d*)?\s*([A-Za-z]\w*)\s*", part)
        need(m is not None and m[2] in index, f"not a complex: {text!r}")
        need(y[index[m[2]]] == 0, f"substance twice in {text!r}")
        y[index[m[2]]] = int(m[1] or 1)
    return tuple(y)


def polynomial(text, index):
    """'A*D + B*C - 5/2*A*C^2' -> {exponent vector: coefficient}"""
    need(isinstance(text, str), f"not a polynomial: {text!r}")
    t = re.sub(r"\s+", "", text)
    need(re.fullmatch(r"[+-]?[\w^*/]+([+-][\w^*/]+)*", t) is not None, f"not a polynomial: {text!r}")
    p = {}
    for sign, term in re.findall(r"([+-]?)([^+-]+)", t):
        c, y = F(-1 if sign == "-" else 1), [0] * len(index)
        for factor in term.split("*"):
            if re.fullmatch(r"\d+(/[1-9]\d*)?", factor):
                c *= F(factor)
                continue
            m = re.fullmatch(r"([A-Za-z]\w*)(\^([1-9]\d*))?", factor)
            need(m is not None and m[1] in index, f"unknown factor {factor!r} in {text!r}")
            y[index[m[1]]] += int(m[3] or 1)
        add(p, tuple(y), c)
    return p


def add(p, y, c):
    c += p.get(y, 0)
    if c:
        p[y] = c
    else:
        p.pop(y, None)


def times(p, q):
    r = {}
    for y, a in p.items():
        for z, b in q.items():
            add(r, tuple(i + j for i, j in zip(y, z)), a * b)
    return r


def value(p, x):
    total = F(0)
    for y, c in p.items():
        for xi, e in zip(x, y):
            c *= xi ** e
        total += c
    return total


def derivative(p, i):
    r = {}
    for y, c in p.items():
        if y[i]:
            add(r, y[:i] + (y[i] - 1,) + y[i + 1:], c * y[i])
    return r


def reduce_(rows):
    """reduced row echelon form over the rationals; returns (rows without zero rows, pivot columns)"""
    m = [[F(v) for v in r] for r in rows]
    pivots, k = [], 0
    for c in range(len(m[0]) if m else 0):
        p = next((i for i in range(k, len(m)) if m[i][c]), None)
        if p is None:
            continue
        m[k], m[p] = m[p], m[k]
        m[k] = [v / m[k][c] for v in m[k]]
        for i in range(len(m)):
            if i != k and m[i][c]:
                q = m[i][c]
                m[i] = [a - q * b for a, b in zip(m[i], m[k])]
        pivots.append(c)
        k += 1
    return m[:k], pivots


def orthogonal(rows, n):
    """basis of all vectors c with c.r = 0 for every row r"""
    m, pivots = reduce_(rows)
    basis = []
    for free in range(n):
        if free in pivots:
            continue
        c = [F(0)] * n
        c[free] = F(1)
        for r, p in zip(m, pivots):
            c[p] = -r[free]
        basis.append(c)
    return basis


def reachable(start, edges):
    seen, todo = {start}, [start]
    while todo:
        for z in edges.get(todo.pop(), ()):
            if z not in seen:
                seen.add(z)
                todo.append(z)
    return seen


def check(data):
    need(isinstance(data, dict), "the file must contain one JSON object")
    species = data.get("species")
    need(isinstance(species, list) and species and all(isinstance(s, str) and re.fullmatch(r"[A-Za-z]\w*", s) for s in species)
         and len(set(species)) == len(species), "bad list of substances")
    n, index = len(species), {s: i for i, s in enumerate(species)}
    # 1. the network
    reactions = []
    need(isinstance(data.get("reactions"), list) and data["reactions"], "no reactions")
    for r in data["reactions"]:
        need(isinstance(r, list) and len(r) == 3, f"bad reaction {r!r}")
        y, z, k = complex_(r[0], index), complex_(r[1], index), number(r[2])
        need(y != z, f"nothing happens in {r!r}")
        need(k > 0, f"rate constant not positive in {r!r}")
        reactions.append((y, z, k))
    need(len({(y, z) for y, z, _ in reactions}) == len(reactions), "a reaction occurs twice")
    out, both = {}, {}
    for y, z, _ in reactions:
        out.setdefault(y, set()).add(z)
        both.setdefault(y, set()).add(z)
        both.setdefault(z, set()).add(y)
    for y, z, _ in reactions:
        need(y in reachable(z, out), "not weakly reversible: a reaction lies on no cycle")
    complexes = sorted(both)
    components = len({frozenset(reachable(y, both)) for y in complexes})
    vectors = [[b - a for a, b in zip(y, z)] for y, z, _ in reactions]
    s = len(reduce_(vectors)[1])
    info = dict(substances=n, complexes=len(complexes), reactions=len(reactions), components=components, dimension=s,
                deficiency=len(complexes) - components - s, molecules=max(sum(y) for y in complexes),
                reversible=all(y in out.get(z, ()) for y, z, _ in reactions))
    # 2. the identity f = M U
    f = [{} for _ in species]
    for (y, z, k), v in zip(reactions, vectors):
        for i in range(n):
            if v[i]:
                add(f[i], y, k * v[i])
    need(isinstance(data.get("zero_on"), list) and data["zero_on"], "no polynomials U")
    U = [polynomial(t, index) for t in data["zero_on"]]
    need(all(U), "one of the polynomials U is zero")
    M = data.get("multipliers")
    need(isinstance(M, dict) and set(M) == set(species), "there must be multipliers for every substance")
    for i, name in enumerate(species):
        need(isinstance(M[name], list) and len(M[name]) == len(U), f"wrong number of multipliers for {name}")
        total = {}
        for t, u in zip(M[name], U):
            if t != "0":
                for y, c in times(polynomial(t, index), u).items():
                    add(total, y, c)
        need(total == f[i], f"the identity for {name} is wrong")
    # 3. the point
    x = data.get("point")
    need(isinstance(x, dict) and set(x) == set(species), "the point must have a value for every substance")
    x = [number(x[name]) for name in species]
    need(all(v > 0 for v in x), "the point is not positive")
    need(all(value(u, x) == 0 for u in U), "one of the polynomials U is not 0 at the point")
    laws = orthogonal(vectors, n)
    rows = [[value(derivative(u, i), x) for i in range(n)] for u in U] + laws
    need(len(reduce_(rows)[1]) == len(rows), "the gradients and conservation laws are not independent at the point")
    need(len(rows) < n, "the equations leave no free direction")
    info["laws"], info["dimension_of_steady_states"] = len(laws), n - len(rows)
    return info


def main(files):
    here = os.path.dirname(os.path.abspath(__file__))
    files = files or [os.path.join(here, f) for f in sorted(os.listdir(here)) if f.endswith(".json")]
    good = True
    for name in files:
        try:
            with open(name, encoding="utf-8") as h:
                i = check(read(h.read()))
            what = {1: "a curve", 2: "a surface"}.get(i["dimension_of_steady_states"], f"a set of dimension {i['dimension_of_steady_states']}")
            print(f"{os.path.basename(name)}: PROVED, {what} of positive steady states in one class\n"
                  f"    deficiency {i['deficiency']} = {i['complexes']} complexes - {i['components']} component{'s' * (i['components'] > 1)}"
                  f" - dimension {i['dimension']};  {i['substances']} substances, {i['reactions']} reactions"
                  f"{' (reversible)' if i['reversible'] else ''}, at most {i['molecules']} molecules in a complex")
        except (Refused, OSError, ValueError, RecursionError) as e:
            good = False
            print(f"{os.path.basename(name)}: REFUSED: {e}")
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
