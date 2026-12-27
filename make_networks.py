"""Writes the network files.  k = 5/2 everywhere, so that whole-number steady states exist."""
import json, os

HERE = os.path.dirname(os.path.abspath(__file__))
K = "5/2"


def write(name, title, species, reactions, zero_on, multipliers, point):
    data = dict(title=title, species=species, reactions=reactions, zero_on=zero_on, multipliers=multipliers, point=point)
    with open(os.path.join(HERE, name), "w", encoding="utf-8", newline="\n") as h:
        h.write("{\n" + ",\n".join(f' "{key}": ' + (json.dumps(v) if key in ("title", "species", "point") else
                ("[\n  " + ",\n  ".join(json.dumps(r) for r in v) + "\n ]") if isinstance(v, list) else
                "{\n  " + ",\n  ".join(f"{json.dumps(a)}: {json.dumps(b)}" for a, b in v.items()) + "\n }") for key, v in data.items()) + "\n}\n")


def complex_(counts):
    return " + ".join(("" if c == 1 else str(c)) + s for s, c in counts.items() if c) or "0"


def mono(counts, sign=1, factor=""):
    body = "*".join(s if c == 1 else f"{s}^{c}" for s, c in counts.items() if c)
    return ("-" if sign < 0 else "") + factor + (body or "1")


def ring(m, fixed=None):
    """ring of 2m substances; `fixed` is left out (its amount is 1)"""
    names = "ABCDEFGHIJ"[:2 * m]
    n = 2 * m
    keep = [s for s in names if s != fixed]

    def cut(counts):
        return {s: c for s, c in counts.items() if s != fixed}

    reactions, flow = [], []
    for i in range(n):
        y = {s: 1 for s in names}
        y[names[(i + m) % n]] += 1
        y[names[(i + m + 1) % n]] -= 1
        z = dict(y)
        z[names[i]] -= 1
        z[names[(i + 1) % n]] += 1
        reactions += [[complex_(cut(y)), complex_(cut(z)), 5], [complex_(cut(z)), complex_(cut(y)), 2]]
        # flow i = 2 (product of all) - 2 U_j (product of all) / (two of them)
        a, b = names[i], names[(i + m + 1) % n]
        flow.append((i % m, {s: 1 for s in names if s not in (a, b)}))
    U = []
    for i in range(m):
        a, b, c, d = (names[(i + j) % n] for j in (0, 1, m, m + 1))
        U.append(f"{mono(cut({b: 1, c: 1}))} + {mono(cut({a: 1, d: 1}))} - {K}*{mono(cut({a: 1, c: 1}))}")
    mult = {}
    for j, s in enumerate(names):
        if s == fixed:
            continue
        row = [[] for _ in range(m)]
        for (u, c), sign in ((flow[j], 1), (flow[j - 1], -1)):          # s' = flow(j-1) - flow(j)
            row[u].append(mono(cut(c), sign, "2*"))
        mult[s] = [(" + ".join(t).replace("+ -", "- ") or "0") for t in row]
    x = [1]
    for i in range(n - 1):
        x.append(x[-1] * 2 if i < m else x[-1] // 2)
    point = {s: v for s, v in zip(names, x) if s != fixed}
    if fixed:
        v = x[names.index(fixed)]
        point = {s: (str(w) if v == 1 else (str(w // v) if w % v == 0 else f"{w}/{v}")) for s, w in point.items()}
    return keep, reactions, U, mult, point


write("ring.json", "four substances in a ring: deficiency 1", *ring(2))
write("three_substances.json", "the same network without D: deficiency 1 with three substances", *ring(2, "D"))
write("six_substances.json", "six substances in a ring: deficiency 1, a surface of steady states", *ring(3))

# at most two molecules in a complex: PX stands for 2X, and ZAB for the catalyst B + 2C of the step A -> B, and so on
names = "ABCD"
reactions, U, mult = [], [], {}
species = list(names) + ["P" + s for s in names] + ["Z" + names[i] + names[(i + 1) % 4] for i in range(4)]
_, _, U0, _, _ = ring(2)
U += U0
for s in names:
    reactions += [[f"2{s}", f"P{s}", 1], [f"P{s}", f"2{s}", 1]]
    U.append(f"P{s} - {s}^2")
for i in range(4):
    a, b, c = (names[(i + j) % 4] for j in range(3))
    reactions += [[f"{b} + P{c}", f"Z{a}{b}", 1], [f"Z{a}{b}", f"{b} + P{c}", 1]]
    U.append(f"Z{a}{b} - {b}*P{c}")
for i in range(4):
    a, b = names[i], names[(i + 1) % 4]
    reactions += [[f"{a} + Z{a}{b}", f"{b} + Z{a}{b}", 5], [f"{b} + Z{a}{b}", f"{a} + Z{a}{b}", 2]]
# U = [U1, U2, E_A..E_D (E_s = Ps - s^2), G_1..G_4 (G_i = Zab - b Pc)]
# flow of step i:  (5a - 2b) Zab = (5a - 2b)(b c^2 + G_i + b E_c)  and  (5a - 2b) b c^2 = 2abcd - 2 U_j b c
zero = lambda: [[] for _ in U]
rows = {s: zero() for s in species}


def add(s, j, text, sign):
    rows[s][j].append((sign, text))


for i in range(4):
    a, b, c, d = (names[(i + j) % 4] for j in range(4))
    parts = [(i % 2, [(-1, f"2*{b}*{c}")]), (6 + i, [(1, f"5*{a}"), (-1, f"2*{b}")]), (2 + names.index(c), [(1, f"5*{a}*{b}"), (-1, f"2*{b}^2")])]
    for j, terms in parts:
        for sg, t in terms:
            add(a, j, t, -sg)
            add(b, j, t, sg)
    for s, sg in ((b, 1), (f"P{c}", 1), (f"Z{a}{b}", -1)):              # binding b + Pc <-> Zab, net backward flow G_i
        add(s, 6 + i, "1", sg)
for i, s in enumerate(names):                                           # 2s <-> Ps, net backward flow E_s
    add(s, 2 + i, "2", 1)
    add(f"P{s}", 2 + i, "1", -1)
for s in species:
    mult[s] = [(" ".join(("+ " if sg > 0 else "- ") + t for sg, t in row).removeprefix("+ ") if row else "0") for row in rows[s]]
x = dict(zip(names, (1, 2, 4, 2)))
point = dict(x)
point.update({"P" + s: x[s] ** 2 for s in names})
point.update({"Z" + names[i] + names[(i + 1) % 4]: x[names[(i + 1) % 4]] * x[names[(i + 2) % 4]] ** 2 for i in range(4)})
write("two_molecules.json", "twelve substances, at most two molecules in a complex: deficiency 1", species, reactions, U, mult, point)

# one connected component: 3A + B <-> D + A + 2B (2, 7), D + A + 2B -> 3B + C (2), and so on around the ring
reactions = []
for i in range(4):
    a, b, c, d = (names[(i + j) % 4] for j in range(4))
    y, z, w = f"3{a} + {b}", f"{d} + {a} + 2{b}", f"3{b} + {c}"
    reactions += [[y, z, 2], [z, y, 7], [z, w, 2]]
U = [f"A^2 + C^2 - {K}*B*D", f"B^2 + D^2 - {K}*A*C"]
# f = 2 U1 (A B alpha + C D alpha'') + 2 U2 (B C alpha' + D A alpha'''), alpha = (-2, 1, 0, 1) and its shifts
mult = {s: [[], []] for s in names}
for i in range(4):
    for j, c in enumerate((-2, 1, 0, 1)):
        if c:
            mult[names[(i + j) % 4]][i % 2].append((c, names[i] + "*" + names[(i + 1) % 4]))
mult = {s: [" ".join(("+ " if c > 0 else "- ") + f"{2 * abs(c)}*{t}" for c, t in row).removeprefix("+ ") for row in r] for s, r in mult.items()}
write("connected.json", "one connected component, 8 complexes: deficiency 4", list(names), reactions, U, mult, dict(A=2, B=2, C=1, D=1))
