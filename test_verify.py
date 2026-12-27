"""Tests for verify.py and for the formulas in PROOFS.md.  Only the standard library."""
import copy, json, math, os, random, sys
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from verify import Refused, add, check, polynomial, read, times

passed = failed = 0


def test(name, ok):
    global passed, failed
    passed, failed = passed + bool(ok), failed + (not ok)
    print(("ok      " if ok else "FAILED  ") + name)


def load(name):
    with open(os.path.join(HERE, name), encoding="utf-8") as h:
        return json.load(h)


def refused(name, change, base="ring.json", word=None):
    d = load(base)
    r = change(d)
    if isinstance(r, dict) and "species" in r:
        d = r
    try:
        check(d)
        test(name, False)
    except Refused as e:
        test(name + f"  [{str(e)[:60]}]", word is None or word in str(e))


# 1. the networks and their numbers: complexes, components, dimension, deficiency, molecules, dimension of the set of steady states
expected = {"ring.json": (8, 4, 3, 1, 4, 1), "three_substances.json": (8, 4, 3, 1, 4, 1), "six_substances.json": (12, 6, 5, 1, 6, 2),
            "two_molecules.json": (24, 12, 11, 1, 2, 1), "connected.json": (8, 1, 3, 4, 4, 1)}
for name, numbers in expected.items():
    i = check(load(name))
    test(f"{name} is proved and has the stated numbers", numbers == tuple(i[k] for k in (
        "complexes", "components", "dimension", "deficiency", "molecules", "dimension_of_steady_states")))
    test(f"{name}: deficiency + components >= 4 (Theorem 6)", i["deficiency"] + i["components"] >= 4)
    test(f"{name}: reversible as stated", i["reversible"] == (name != "connected.json"))


# 2. an independent look: a separate evaluation of the equations (floating point) at many points of the set of steady states
def speed(data, x):
    s = data["species"]
    f, size = [0.0] * len(s), 0.0
    for left, right, k in data["reactions"]:
        y, z = {}, {}
        for text, side in ((left, y), (right, z)):
            for part in text.split(" + "):
                digits = "".join(c for c in part[:2] if c.isdigit())
                side[part[len(digits):]] = int(digits or 1)
        rate = k * math.prod(x[a] ** e for a, e in y.items())
        size = max(size, rate)
        for i, a in enumerate(s):
            f[i] += rate * (z.get(a, 0) - y.get(a, 0))
    return max(map(abs, f)) / size


rng = random.Random(1)


def ring_point(m, k=2.5):
    while True:
        p = [rng.uniform(0, k) for _ in range(m - 1)]
        c = 1 / math.prod(q * (k - q) for q in p)
        if k * k / 4 > c:
            p.append(k / 2 + rng.choice((-1, 1)) * math.sqrt(k * k / 4 - c))
            break
    x = [1.0]
    for q in (p + [k - q for q in p])[:-1]:
        x.append(x[-1] * q)
    return x


for name, m in (("ring.json", 2), ("six_substances.json", 3), ("three_substances.json", 2), ("two_molecules.json", 2)):
    d, worst = load(name), 0
    for _ in range(300):
        v = ring_point(m)
        if name == "three_substances.json":
            v = [a / v[3] for a in v[:3]]
        x = dict(zip("ABCDEF", v))
        if name == "two_molecules.json":
            x.update({"P" + s: x[s] ** 2 for s in "ABCD"})
            x.update({"Z" + a + b: x[b] * x[c] ** 2 for a, b, c in ("ABC", "BCD", "CDA", "DAB")})
        worst = max(worst, speed(d, x))
    test(f"{name}: 300 random points of the set are steady (separate calculation, error {worst:.0e})", worst < 1e-10)
d, worst = load("connected.json"), 0
for _ in range(300):
    while True:
        t = math.exp(rng.uniform(-2, 2))
        c = 6.25 / (t + 1 / t)
        if c > 2:
            break
    s = (c + rng.choice((-1, 1)) * math.sqrt(c * c - 4)) / 2                 # A/C = t, B/D = s, (t + 1/t)(s + 1/s) = 25/4
    cc = 1.0
    dd = math.sqrt((t * t + 1) / (2.5 * s))
    worst = max(worst, speed(d, dict(A=t * cc, B=s * dd, C=cc, D=dd)))
test(f"connected.json: 300 random points of the set are steady (separate calculation, error {worst:.0e})", worst < 1e-10)
test("control: a point off the curve is not steady", speed(load("ring.json"), dict(A=1, B=2, C=3, D=3)) > 1e-3)
for x in ((1, 2, 4, 2), (2, 4, 2, 1), (4, 2, 1, 2), (2, 1, 2, 4), (9, 9, 9, 9)):
    test(f"ring.json: {x} is a steady state", speed(load("ring.json"), dict(zip("ABCD", x))) == 0)

# 3. the formulas of PROOFS.md for a general constant k (forward k, back 1), as identities of polynomials in A, B, C, D, k
ix = {s: i for i, s in enumerate("ABCDk")}


def P(t):
    return polynomial(t, ix)


def plus(*ps):
    r = {}
    for p in ps:
        for y, c in p.items():
            add(r, y, c)
    return r


def scale(p, c):
    return {y: c * v for y, v in p.items()}


def grad(p, f):
    r = {}
    for i in range(4):
        for y, c in p.items():
            if y[i]:
                for z, b in times({y[:i] + (y[i] - 1,) + y[i + 1:]: c * y[i]}, f[i]).items():
                    add(r, z, b)
    return r


U, V, W = P("A*D+B*C-k*A*C"), P("A*B+C*D-k*B*D"), P("A^2*B+B^2*C+C^2*D+D^2*A")
flows = [P("k*A*B*C^2-B^2*C^2"), P("k*B*C*D^2-C^2*D^2"), P("k*C*D*A^2-D^2*A^2"), P("k*D*A*B^2-A^2*B^2")]
f = [plus(flows[i - 1], scale(flows[i], -1)) for i in range(4)]
all4 = P("A*B*C*D")
for i, (pair, u) in enumerate(((P("B*C"), U), (P("C*D"), V), (P("D*A"), U), (P("A*B"), V))):
    test(f"flow {i + 1} = ABCD - (two of them) times U or V", flows[i] == plus(all4, scale(times(pair, u), -1)))
S, T = P("B*C^3*A+B^2*C^3+D*A^3*C+D^2*A^3"), P("C*D^3*B+C^2*D^3+A*B^3*D+A^2*B^3")
for name, u, v, m2, s, (i, j) in (("U", U, V, P("A*C"), S, (0, 2)), ("V", V, U, P("B*D"), T, (1, 3))):
    dm = grad(m2, f)
    left = plus(times(m2, grad(u, f)), scale(times(u, dm), -1))
    right = plus(scale(times(s, u), -1), times(times(m2, W), v))
    test(f"equation for the change of {name}", left == right)
# the connected network for a general k: 3A+B <-> D+A+2B (1, k+1), D+A+2B -> 3B+C (1) and its shifts
names, g = "ABCD", [{} for _ in range(4)]
for i in range(4):
    a, b, c, d = (names[(i + j) % 4] for j in range(4))
    y, z, w = (P(q) for q in (f"{a}^3*{b}", f"{d}*{a}*{b}^2", f"{b}^3*{c}"))
    for start, end, rate in ((y, z, P("1")), (z, y, P("k+1")), (z, w, P("1"))):
        (e0,), (e1,) = start, end
        for j in range(4):
            if e1[j] != e0[j]:
                for q, v in times(start, rate).items():
                    add(g[j], q, v * (e1[j] - e0[j]))
U1, U2, u = P("A^2+C^2-k*B*D"), P("B^2+D^2-k*A*C"), (-2, 1, 0, 1)
for j in range(4):
    right = {}
    for i in range(4):                                                   # shift i: factor (letter i)(letter i+1), vector u shifted i times
        right = plus(right, scale(times(P(names[i] + "*" + names[(i + 1) % 4]), (U1, U2)[i % 2]), u[(j - i) % 4]))
    test(f"connected network, equation for {names[j]}, every k", g[j] == right)
det = plus(times(S, T), scale(times(all4, times(W, W)), -1))
# no common factor: the two combinations used in PROOFS.md
CUAV, AUCV = plus(times(P("C"), U), scale(times(P("A"), V), -1)), plus(times(P("A"), U), scale(times(P("C"), V), -1))
test("right-hand side of A is B (C U - A V)", f[0] == times(P("B"), CUAV))
test("right-hand side of C is D (A U - C V)", f[2] == times(P("D"), AUCV))
test("A (CU - AV) - C (AU - CV) = (C^2 - A^2) V", plus(times(P("A"), CUAV), scale(times(P("C"), AUCV), -1)) == times(P("C^2-A^2"), V))
test("C (CU - AV) - A (AU - CV) = (C^2 - A^2) U", plus(times(P("C"), CUAV), scale(times(P("A"), AUCV), -1)) == times(P("C^2-A^2"), U))
squares = plus(times(P("A^3*C^3"), times(P("B^2-D^2"), P("B^2-D^2"))), times(P("B^3*D^3"), times(P("A^2-C^2"), P("A^2-C^2"))),
               times(P("A^2*B^3*C+C^2*D^3*A"), times(P("A*D-B*C"), P("A*D-B*C"))), times(P("B^2*C^3*D+D^2*A^3*B"), times(P("A*B-C*D"), P("A*B-C*D"))))
test("S T - ABCD W^2 is the stated sum of squares", det == squares)

# 4. damaged files must be refused
for r in range(8):
    refused(f"rate constant {r + 1} changed", lambda d, r=r: d["reactions"][r].__setitem__(2, 3), word="identity")
refused("one reaction left out", lambda d: d["reactions"].pop(1), word="cycle")
refused("reaction twice", lambda d: d["reactions"].append(d["reactions"][0]), word="twice")
refused("rate constant 0", lambda d: d["reactions"][0].__setitem__(2, 0), word="positive")
refused("negative rate constant", lambda d: d["reactions"][0].__setitem__(2, -5), word="positive")
refused("decimal rate constant", lambda d: d["reactions"][0].__setitem__(2, 5.0), word="exact")
refused("rate constant true", lambda d: d["reactions"][0].__setitem__(2, True), word="exact")
refused("unknown substance", lambda d: d["reactions"][0].__setitem__(0, "A + X"), word="complex")
refused("reaction that does nothing", lambda d: d["reactions"][0].__setitem__(1, d["reactions"][0][0]), word="nothing")
refused("point off the curve", lambda d: d["point"].update(A=2), word="not 0")
refused("point with a zero", lambda d: d.update(point=dict(A=0, B=0, C=0, D=0)), word="positive")
refused("negative point", lambda d: d.update(point=dict(A=-1, B=-2, C=-4, D=-2)), word="positive")
refused("point incomplete", lambda d: d["point"].pop("A"), word="point")
refused("the centre as point (U is not 0 there)", lambda d: d.update(point=dict(A=1, B=1, C=1, D=1)), word="not 0")
refused("wrong multiplier", lambda d: d["multipliers"]["A"].__setitem__(0, "B*C"), word="identity")
refused("missing multipliers", lambda d: d["multipliers"].pop("D"), word="multipliers")
refused("U replaced by 0", lambda d: d["zero_on"].__setitem__(0, "A - A"), word="zero")
refused("U with unknown letter", lambda d: d["zero_on"].__setitem__(0, "A*X"), word="unknown")
refused("U with a bracket", lambda d: d["zero_on"].__setitem__(0, "(A - B)*C"), word="polynomial")
refused("no reactions", lambda d: d.update(reactions=[]), word="reactions")
refused("substance listed twice", lambda d: d["species"].append("A"), word="substances")


def dependent(d):
    d["zero_on"].append("2*B*C + 2*A*D - 5*A*C")
    for v in d["multipliers"].values():
        v.append("0")


refused("a dependent extra polynomial U", dependent, word="independent")
try:
    read(json.dumps(load("ring.json"))[:-1] + ', "reactions": [["A", "B", 1], ["B", "A", 1]]}')
    test("a file with the same key twice", False)
except Refused as e:
    test(f"a file with the same key twice  [{e}]", "twice" in str(e))
# a network with exactly one steady state in each class: the program must not claim infinitely many
one = dict(species=["A", "B"], reactions=[["A", "B", 1], ["B", "A", 1]], zero_on=["B - A"], multipliers=dict(A=["1"], B=["-1"]), point=dict(A=1, B=1))
refused("control: A <-> B has only one steady state in a class", lambda d: one, word="free")
# constants with ratio 2: the ring has only its centre as steady state, and the gradients become dependent there
refused("control: ratio 2, where the curve shrinks to a point", lambda d: d.update(
    reactions=[[a, b, 4 if k == 5 else 2] for a, b, k in d["reactions"]], zero_on=["B*C + A*D - 2*A*C", "C*D + B*A - 2*B*D"], point=dict(A=1, B=1, C=1, D=1)), word="independent")

print(f"\n{passed} passed, {failed} failed")
sys.exit(1 if failed else 0)
