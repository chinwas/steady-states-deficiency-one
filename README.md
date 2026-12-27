# Deficiency one is enough: a small reversible network with a ring of steady states

*27 December 2026. This has not been peer reviewed, and no human expert has checked it yet.*

**Result.** Four substances A, B, C, D react by

    A + B + 2C  <->  2B + 2C
    B + C + 2D  <->  2C + 2D
    C + D + 2A  <->  2D + 2A
    D + A + 2B  <->  2A + 2B

with mass-action kinetics, forward constants 5 and backward constants 2. The network is reversible and has deficiency 1:
8 complexes - 4 components - dimension 3. For every total A + B + C + D it has a whole closed curve of positive steady states.
For the total 9, for example, the states (1, 2, 4, 2), (2, 4, 2, 1), (4, 2, 1, 2) and (2, 1, 2, 4) lie on it.

![36 random starts end on the ring; the ring for other constants](figure.png)

If a weakly reversible network has deficiency 0, every class has exactly one positive steady state (a classical theorem). So **the
smallest deficiency of a weakly reversible network with infinitely many positive steady states in one class is exactly 1**. This answers a
question of Boros, Craciun and Yu ([arXiv 1912.10302](https://arxiv.org/abs/1912.10302), section 5). They also suggest low deficiency as an
extra assumption that might exclude infinitely many steady states. The example shows that deficiency 1 does not.

## Why it is true

Let k = 5/2 be the ratio of the constants, and count time so that the backward constant is 1. The net flow of the first reaction is

    B C^2 (k A - B)  =  ABCD - BC (AD + BC - k AC).

The other three follow by going round the ring. So if

    B/A + D/C = k    and    C/B + A/D = k,

all four net flows are equal to ABCD. As much A turns into B as B into C, C into D and D into A, and nothing changes. With p = B/A and
q = C/B the two conditions become one, p (k - p) q (k - q) = 1, and for k > 2 that is a closed curve.

## Overview

| Question of the paper, for weakly reversible networks | Best known before | Now |
|---|---|---|
| Smallest deficiency | 4 (example) | **exactly 1** |
| Smallest number of complexes | 9 (example) | 8 (example); at least 6 are needed |
| Smallest number of reactions | 12 (example) | 8 (example); at least 6 are needed |
| Smallest degree | 2 (exact; C. White, 25 December 2026) | 2, and together with deficiency 1 |

Also proved in [PROOFS.md](PROOFS.md):

* **All steady states.** For a ratio k ≤ 2 only the centre A = B = C = D is at rest. For k > 2 there is also the ring, and it attracts all
  states near it.
* **The ring is as small as possible.** A network of deficiency 1 without conservation laws needs at least 8 complexes. The same holds if all
  complexes have the same number of molecules and only the total amount is conserved, as in the ring.
* **Three substances are enough for deficiency 1** (leave out D everywhere), and two are not. (With a higher deficiency two are enough, as
  the examples of the paper show.)
* **Two molecules are enough.** If the catalysts are replaced by single substances, no complex has more than two molecules. The
  deficiency stays 1. This network has 12 substances.
* **Any dimension.** A ring of 2m substances also has deficiency 1, and its steady states contain a sphere of dimension m - 1.
* **A lower bound.** If a weakly reversible network has infinitely many positive steady states in one class, then deficiency + number of
  components ≥ 4. So a connected network of this kind needs a deficiency of at least 3. `connected.json` is connected and has deficiency 4.
* **No common factor.** The right-hand sides of the ring have no common polynomial factor. The paper asks whether that is possible; the
  first examples are C. White's.

## Check it

    python verify.py             # exact proof for all five networks, less than a second
    python test_verify.py        # 73 tests, a few seconds

Only Python's standard library is needed. The program calculates with whole numbers and fractions and never rounds. For each network it
checks that every reaction lies on a cycle, counts the deficiency, checks the identity between polynomials that makes the points of the
curve steady states, and shows with the implicit function theorem that these points form a curve (or a surface) inside one class.

| File | Substances | Complexes | Components | Deficiency | Reactions | Molecules per complex, at most |
|---|---:|---:|---:|---:|---:|---:|
| `ring.json` (the network above) | 4 | 8 | 4 | 1 | 8 | 4 |
| `three_substances.json` | 3 | 8 | 4 | 1 | 8 | 4 |
| `two_molecules.json` | 12 | 24 | 12 | 1 | 24 | 2 |
| `six_substances.json` (a surface of steady states) | 6 | 12 | 6 | 1 | 12 | 6 |
| `connected.json` (not reversible, only weakly) | 4 | 8 | 1 | 4 | 12 | 4 |

A reaction is written as [left side, right side, rate constant]. `make_networks.py` writes the files, and `figure.py` draws the figure
(it needs numpy, scipy and matplotlib).

## How it was found

In a network of deficiency 1 whose components have deficiency 0, the net flows at a steady state are fixed up to one common factor. I
looked for a curve on which these conditions are not independent. That leads to pairs of reactions whose ratios "backward rate / forward
rate" add up to 1, and two such pairs are enough.

## Limits

* The constants are special. If the four ratios of the constants are changed separately, there is in general no curve of steady states. No
  network has infinitely many steady states for an open set of constants and totals ([arXiv 2412.17798](https://arxiv.org/abs/2412.17798)).
* For general networks I do not know whether 6 or 7 complexes or reactions can be enough, or whether a connected network can have
  deficiency 3. Searches among networks on elliptic curves found no example. That is not a proof.
* That almost every start ends on the ring is only seen in simulations. Proved is that the ring attracts the states near it.
* It is a mathematical example. No real chemical system is claimed.
* I looked for earlier work on 27 December 2026: in the lefttosolve projects, on GitHub, on the web, and in the titles and abstracts of the
  12 papers that OpenAlex lists as citing the source. I found no earlier weakly reversible network of this kind with deficiency below 4,
  but I may have missed one.
* The work has not been peer reviewed. A second Claude agent, who did not know how the result was found, checked the claims, the proofs
  and the programs and found no error that affects a claim. The search, the proofs, the programs and this text were made with the help of an AI system
  (Claude).

## References

* B. Boros, G. Craciun, P. Y. Yu, Weakly reversible mass-action systems with infinitely many positive steady states, SIAM J. Appl.
  Math. 80 (2020) 1936-1946, [arXiv 1912.10302](https://arxiv.org/abs/1912.10302): the questions and the first examples.
* C. White, Weakly reversible networks of degree 3 and 2 with infinitely many positive steady states (25 December 2026), preprint in the
  GitHub repository "infinitely-many-steady-states": the smallest degree is 2.
* E. Feliu, O. Henriksson, B. Pascual-Escudero, The generic geometry of steady state varieties,
  [arXiv 2412.17798](https://arxiv.org/abs/2412.17798): finitely many steady states for generic constants and totals.
* M. Feinberg, Chemical reaction network structure and the stability of complex isothermal reactors I. The deficiency zero and
  deficiency one theorems, Chem. Eng. Sci. 42 (1987) 2229-2268. The deficiency one theorem does not apply here: it needs components whose
  deficiencies add up to the deficiency of the network.
