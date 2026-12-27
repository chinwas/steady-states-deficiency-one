# Proofs

**Notation.** A network has complexes y (vectors of whole numbers ≥ 0) and reactions y → y' with y' ≠ y and rate constants k(y → y') > 0; every complex
belongs to a reaction. Its mass-action equations are x' = f(x) = Σ k(y → y') x^y (y' - y), where x^y = x1^y1 x2^y2 ... . The network is *weakly reversible*
if every reaction lies on a directed cycle. S is the span of all vectors y' - y and s its dimension. A *class* is a nonempty set P = (p + S) ∩ {x > 0}.
c is the number of complexes, l the number of connected components, and δ = c - l - s is the *deficiency*. E is the set of positive steady states in P.

Four known facts are used.

* **(K1)** In a weakly reversible network with δ = 0 every class contains exactly one positive steady state (Horn [1], Feinberg [2, 3]).
* **(K2)** A steady state x is *complex balanced* if for every complex y the total rate of the reactions into y equals the total rate of those out of y. If a
  network with given constants has one positive steady state of this kind, then every class contains exactly one positive steady state (Horn, Jackson [4]).
* **(K3)** In a set defined by real polynomial equations that has dimension 1 near a point, the point has a neighbourhood that consists of an even number of arcs
  starting there (Milnor [5], Lemma 3.3; Sullivan [6]).
* **(K4)** If every component of a weakly reversible network has deficiency 0 or 1 and these numbers add up to δ, then every class contains exactly one positive
  steady state (the deficiency one theorem of Feinberg [3]).

## 1. The ring network

Four substances A, B, C, D, forward constants k > 0 and backward constants 1 (the time unit can be chosen so):

A+B+2C ⇌ 2B+2C,  B+C+2D ⇌ 2C+2D,  C+D+2A ⇌ 2D+2A,  D+A+2B ⇌ 2A+2B.

It is reversible, with c = 8, l = 4 and S = {v : v1+v2+v3+v4 = 0}, so s = 3 and **δ = 8 - 4 - 3 = 1**. The classes are given by the total A+B+C+D. Let

U = AD + BC - kAC,  V = AB + CD - kBD.

The four net flows are

F1 = BC²(kA - B) = ABCD - BC·U,  F2 = CD²(kB - C) = ABCD - CD·V,  F3 = DA²(kC - D) = ABCD - DA·U,  F4 = AB²(kD - A) = ABCD - AB·V,

and A' = F4 - F1, B' = F1 - F2, C' = F2 - F3, D' = F3 - F4.

**Theorem 1.** *The positive steady states with a given total are the centre A = B = C = D and the points with U = V = 0. For k < 2 there are no points of the
second kind, for k = 2 only the centre is one, and for k > 2 they form a smooth closed curve that does not contain the centre.*

*Proof.* If U = V = 0, all four flows are equal to ABCD, so nothing changes. Conversely let F1 = F2 = F3 = F4. If U = 0, then F1 = F2 gives V = 0. In the same way V = 0
gives U = 0. If U ≠ 0 ≠ V, then F1 = F3 gives BC = DA, and F2 = F4 gives CD = AB. Multiplying, C²·BD = A²·BD, so A = C and then B = D. Now F1 = F2 gives BU = DV, so U = V, that
is 2AB - kA² = 2AB - kB², and A = B.

Let p = B/A, q = C/B, r = D/C, t = A/D. Then pqrt = 1. Dividing U by AC and V by BD, the equations U = V = 0 become p + r = k and q + t = k. So the solutions with a given total
correspond one to one, continuously in both directions, to the points of

{(p, q) : 0 < p, q < k, φ(p) φ(q) = 1}, φ(p) = p (k - p),

namely (A, B, C, D) is a multiple of (1, p, pq, pq(k - p)). The largest value of φ is k²/4, only at p = k/2. So there is no solution for k < 2 and only p = q = 1 for k = 2. For k > 2 the function
log φ(p) + log φ(q) is strictly concave on the square and tends to -∞ at its boundary. The set where it is ≥ 0 is compact and convex and has (k/2, k/2) in its interior. The gradient vanishes only there. So the
boundary, where the function is 0, is a smooth closed curve. The centre has p = q = 1, which is on the curve only if φ(1)² = (k - 1)² = 1, that is k = 2. ∎

**Corollary.** *The smallest deficiency of a weakly reversible (or reversible) network with infinitely many positive steady states in one class is 1.* Deficiency 0 is impossible by (K1).

**Remark.** The first and third reaction may have the ratio k and the second and fourth another ratio k'. Then V = AB + CD - k'BD, the second condition is q + t = k', and there is a closed curve of steady states exactly if kk' > 4.

**Without D.** Leave out D everywhere (put D = 1). The new equations for A, B, C are the old ones with D = 1. The old equations are homogeneous, so (A/D, B/D, C/D) is a steady state for each point of the curve. Different points of the
curve give different ones, because all have the same total. The eight complexes stay different, there are still four components, and S = R³. So three substances are enough for deficiency 1. (Two are not, see section 5.)

**No common factor.** The right-hand sides are B(CU - AV), C(DV - BU), D(AU - CV), A(BV - DU). They have no common polynomial factor. Such a factor would divide

A (CU - AV) - C (AU - CV) = (C² - A²) V and C (CU - AV) - A (AU - CV) = (C² - A²) U,

apart from the single letters, which are excluded directly. U and V have no common factor, so it would be C - A or C + A. But CU - AV is kA(BD - A²) for C = A and kA(BD - A²) for C = -A, not 0. (Boros, Craciun and Yu asked whether infinitely many steady states are possible without a common factor. The first examples are due to C. White.)

**Theorem 2.** *For k > 2 the curve attracts: every solution that starts close enough to it, in the same class, converges to one of its points.*

*Proof.* Let a = U/(AC) = p + r - k and b = V/(BD) = q + t - k. The curve is the set a = b = 0. A calculation (`test_verify.py` checks it as an identity of polynomials) gives

AC·U' - U·(AC)' = -Q1 U + AC·W V,  BD·V' - V·(BD)' = -Q2 V + BD·W U,

with W = A²B + B²C + C²D + D²A, Q1 = BC³(A+B) + DA³(C+D), Q2 = CD³(B+C) + AB³(D+A). So

a' = -(Q1/AC) a + (BD/AC) W b,  b' = (AC/BD) W a - (Q2/BD) b.

Moreover

Q1 Q2 - ABCD W² = A³C³ (B²-D²)² + B³D³ (A²-C²)² + (A²B³C + C²D³A)(AD-BC)² + (B²C³D + D²A³B)(AB-CD)² ≥ 0,

and this is 0 only if A = C and B = D. On the curve that would mean p = r = k/2 and q = t = k/2, so pq = 1 gives k = 2. So for k > 2 the 2×2 matrix of the system for (a, b) has, at each point of the curve, a negative trace and a positive determinant. Its
eigenvalues have negative real parts. Call the matrix M(x). For x near the curve let R(x) be the positive definite solution of M(x)ᵀR + RM(x) = -1, which depends smoothly on x, and L = (a, b) R(x) (a, b)ᵀ. The right-hand side f is a combination of U and V with bounded
coefficients, so |x'| ≤ const·(|a| + |b|), and L' ≤ -(a² + b²) + const·(|a| + |b|)³ ≤ -(a² + b²)/2 near the curve. So for a start close enough to the curve, a and b tend to 0 exponentially, the length of the path that is still to come is as small as we like, the solution stays near the curve, and it converges. Its limit has a = b = 0. ∎

## 2. More substances: steady-state sets of any dimension

**Theorem 3.** *For every m ≥ 2 there is a reversible network with deficiency 1 whose positive steady states in every class contain a sphere of dimension m - 1.*

*Proof.* Take substances A1, ..., A2m, with indices modulo 2m, and let Π be their product. For each i let y_i be the complex Π·A(i+m)/A(i+m+1) (one molecule of each substance, but two of A(i+m) and none of
A(i+m+1)), and let z_i arise from y_i by turning the molecule Ai into A(i+1). The reactions are y_i ⇌ z_i with constants k and 1. For m = 2 this is the ring network. All 4m complexes are different: y_i lacks exactly one substance; z_i lacks exactly Ai and A(i+m+1), and contains two
molecules of A(i+1) and of A(i+m). There are 2m components, and S = {v : Σ v_j = 0}. So δ = 4m - 2m - (2m-1) = 1.

With p_i = A(i+1)/Ai the net flow of reaction i is Π (k - p_i)/p(i+m). If p_i + p(i+m) = k for i = 1, ..., m, all flows are equal to Π, and nothing changes. These states correspond, for each total, to the points of {p ∈ (0, k)^m : φ(p1) ··· φ(pm) = 1}.
For k > 2 the function Σ log φ(p_i) is strictly concave, tends to -∞ at the boundary of the cube and is positive at (k/2, ..., k/2). So this set is the boundary of a compact convex body in m dimensions. ∎

## 3. Two molecules are enough

Replace the catalysts in the ring network by single substances: PA, PB, PC, PD stand for two molecules of A, B, C, D, and ZAB, ZBC, ZCD, ZDA for the catalysts B+2C, C+2D, D+2A, A+2B. The reactions are

2A ⇌ PA, 2B ⇌ PB, 2C ⇌ PC, 2D ⇌ PD (constants 1),
B+PC ⇌ ZAB, C+PD ⇌ ZBC, D+PA ⇌ ZCD, A+PB ⇌ ZDA (constants 1),
A+ZAB ⇌ B+ZAB, B+ZBC ⇌ C+ZBC, C+ZCD ⇌ D+ZCD, D+ZDA ⇌ A+ZDA (constants k and 1).

**Theorem 4.** *This reversible network has at most two molecules in every complex and deficiency 1. For k > 2 every class contains a closed curve of positive steady states.*

*Proof.* The 24 complexes are different and form 12 components. The reaction vectors span the space of all v with vA+vB+vC+vD + 2(vPA+...+vPD) + 3(vZAB+...+vZDA) = 0, which has dimension 11. So δ = 24 - 12 - 11 = 1. The reactions of the last line do not change the P and Z.
If PA = A², ... and ZAB = BC², ZBC = CD², ZCD = DA², ZDA = AB², the reactions of the first two lines have net flow 0, and those of the last line have the flows F1, ..., F4 of section 1. So all points with U = V = 0 are steady states. They form a cone: U and V are
homogeneous. The conserved total

A+B+C+D + 2(A²+B²+C²+D²) + 3(BC²+CD²+DA²+AB²)

grows strictly from 0 to ∞ along each ray of this cone. So each ray, that is, each point of the closed curve of Theorem 1, gives exactly one steady state in each class, and it depends continuously on the point. ∎

So the smallest possible degree and the smallest possible deficiency can occur together: with at most one molecule in every complex all complexes of a component are single substances (or 0), and there is only one
positive steady state in each class; see also C. White's preprint, where 2 is shown to be the smallest degree.

## 4. One connected component

**Theorem 5.** *For k > 2 the network*

3A+B ⇌ D+A+2B (1 and k+1),  D+A+2B → 3B+C (1), *and the same with A → B → C → D → A shifted once, twice and three times,*

*is weakly reversible and connected. It has 8 complexes, 12 reactions and deficiency 4, and every class contains a closed curve of positive steady states.*

*Proof.* The cycle 3A+B → D+A+2B → 3B+C → A+B+2C → 3C+D → ... passes all 8 complexes, so the network is connected and weakly reversible, and s = 3: δ = 8 - 1 - 3 = 4. With

U1 = A² + C² - kBD,  U2 = B² + D² - kAC,  u = (-2, 1, 0, 1), and u', u'', u''' for u shifted once, twice and three times,

the right-hand side is f = U1 (AB u + CD u'') + U2 (BC u' + DA u'''). (`test_verify.py` checks this for every k.) So all points with U1 = U2 = 0 are steady states. With g = A/C and h = B/D the two equations become g + 1/g = k BD/(AC) and h + 1/h = k AC/(BD). They are equivalent to (g + 1/g)(h + 1/h) = k²
together with BD/(AC) = (g + 1/g)/k. The first equation describes a closed curve in the plane of (log g, log h), because log cosh is strictly convex; the second fixes the ratio of C and D, and the total fixes the rest. ∎

## 5. Lower bounds

**Theorem 6.** *If a weakly reversible network has infinitely many positive steady states in one class, then δ + l ≥ 4.*

So a connected network with infinitely many positive steady states in one class has a deficiency of at least 3. And because s ≥ 2 (Lemma 2), every weakly reversible network with infinitely many positive steady states in one class, connected or not, has c = δ + l + s ≥ 6 complexes. Each complex is the start of a
reaction, so there are at least 6 reactions.

**Lemma 1.** *E is compact.* (See also Peng, Deng, Zou and Li [7]. Here is a short proof.)

*Proof.* Otherwise there are x(1), x(2), ... in E with L_j = max |log x_i(j)| → ∞, and after passing to a subsequence log x(j)/L_j converges to a vector w ≠ 0. Let K be a component and h the largest value of w·y on K. If w·y is not constant on K, some reaction y → y' has w·y = h > w·y',
because K is strongly connected. Every reaction of K along which w·y grows starts at a complex with w·y < h, so its rate, exp(L_j (w·y + o(1))) up to a constant factor, is negligible against the rate of that one. So w·f_K(x(j)) < 0 for large j, where f_K is the part of f from K. If w·y is constant on K, then w·f_K = 0.
The sum over all K is w·f = 0. So w·y is constant on every component, that is, w is orthogonal to S. Hence w·x(j) = w·p for all j. If some w_i > 0, the left side tends to +∞. If all w_i ≤ 0, it tends to 0, but w·p < 0. Both are contradictions. ∎

**Lemma 2.** *If E is infinite, it contains a simple closed curve. In particular s ≥ 2.*

*Proof.* Let Z be the set of all real zeros of f in p + S. E = Z ∩ {x > 0} is open in Z, and compact by Lemma 1. Since it is infinite, its dimension is at least 1. If the dimension is 2 or more, E contains a disc of dimension 2 and so a circle. If it is 1, then by (K3)
E is, apart from isolated points, a finite graph in which an even number of edges, at least 2, meets at every vertex. Such a graph contains a cycle. ∎

**Proof of Theorem 6.** Let V be the set of complexes. For ψ ∈ R^V let (Bψ)_y = Σ k(y' → y) ψ_y' - Σ k(y → y') ψ_y, the net gain of the complex y, and

K = {ψ ∈ R^V : Σ_y (Bψ)_y y = 0}.  For ψ with positive entries let Φ(ψ) = Σ k(y → y') ψ_y log(ψ_y'/ψ_y).

(a) *dim K = δ + l.* The image of B consists of all vectors whose entries sum to 0 on each component, because the components are strongly connected; its dimension is c - l. The map (g_y) ↦ Σ g_y y sends this space onto S. So dim K = c - s = δ + l.

(b) *Φ is concave and Φ(λψ) = λΦ(ψ) for λ > 0.* The second derivative of Φ at ψ in the direction τ is -Σ k(y → y') ψ_y (τ_y/ψ_y - τ_y'/ψ_y')² ≤ 0.

(c) *For x ∈ E let ψ(x) = (x^y)_y. Then ψ(x) ∈ K and Φ(ψ(x)) = 0.* Indeed Σ (Bψ(x))_y y = f(x) = 0, and log(x^y') - log(x^y) = (y' - y)·log x, so Φ(ψ(x)) = f(x)·log x = 0.

(d) *There is a positive T with BT = 0, and Φ(T) = 0.* T exists because the components are strongly connected. Φ(T) = Σ_y (BT)_y log T_y = 0.

(e) *ψ(x) is a multiple of ψ(x') only if x = x'* (x, x' ∈ E). If ψ(x) = λψ(x'), then (y - y')·(log x - log x') = 0 for all complexes y, y'. So log x - log x' is orthogonal to S, and x - x' ∈ S. So Σ (x_i - x'_i)(log x_i - log x'_i) = 0, and all terms are ≥ 0.

Let E be infinite and suppose δ + l ≤ 3. Let K1 be the set of all positive ψ ∈ K with Σ ψ_y = 1. It contains a multiple of T, so it is a nonempty open convex subset of an affine space of dimension δ + l - 1 ≤ 2. By Lemma 2, (c) and (e) the map x ↦ ψ(x)/Σψ_y(x)
sends a simple closed curve in E to a simple closed curve Γ in K1, on which Φ = 0. So the dimension is 2. Let G be the inside of Γ. Since K1 is convex, G ⊂ K1.

*Φ > 0 in G.* On every line through a point ψ of G, the piece that lies in G and contains ψ is a segment with both ends on Γ, where Φ = 0. So Φ(ψ) ≥ 0 by concavity. Suppose Φ(ψ) = 0. Then, again by concavity, Φ = 0 on all these segments. So the second derivative of Φ at ψ is 0 in every direction τ of the plane, and (b) gives
τ_y/ψ_y = τ_y'/ψ_y' for every reaction y → y'. For τ = ψ this holds as well, and these τ span K. So every τ ∈ K is a multiple of ψ on each component, and dim K ≤ l. By (a), δ = 0, which contradicts (K1).

*Where is T?* Let T be scaled so that T ∈ K1. It is not in G, because Φ(T) = 0. It is not on Γ: if T is a multiple of ψ(x) with x ∈ E, then Bψ(x) = 0, that is, x is complex balanced, and by (K2) E has only one element. So T lies outside Γ. Take a point of G and join it to T by a segment. It lies in K1 and crosses Γ at a point strictly between its
ends. There Φ = 0. But Φ is concave, 0 at T and positive at the other end, so it is positive strictly between them. This is a contradiction. ∎

**Theorem 7.** *Let a weakly reversible network of deficiency 1 have infinitely many positive steady states in one class, and let all its complexes lie in one translate y0 + S of S. (This is so if there is no conservation law, or if all complexes have the same number of molecules and
the total amount is the only conserved quantity.) Then it has at least 8 complexes, and so at least 8 reactions.*

So in this family the ring network is as small as possible, with and without D.

*Proof. Setting.* The deficiencies of the components add up to at most δ = 1. By (K4) the sum is not 1, so all components L1, ..., Ll have deficiency 0: the complexes of L_i are affinely independent. Let S_i be the span of the differences of complexes of L_i. Then s_1 + ... + s_l = s + 1, so up to a factor there is
exactly one relation σ_1 + ... + σ_l = 0 with σ_i ∈ S_i, not all 0. Equivalently, there is, up to a factor, exactly one vector d ≠ 0 in R^V with Σ d_y y = 0 whose entries sum to 0 on every component, and σ_i = Σ d_y y over L_i. For x ∈ E the vector Bψ(x) has these two properties, so
Bψ(x) = λ(x) d. By (K2), λ(x) ≠ 0. Let Γ be a simple closed curve in E (Lemma 2). λ has one sign on it; choose d so that λ > 0.

Let T be as in (d) above, and let h satisfy Bh = d. On each component the solutions ψ of Bψ = d are h + αT with a real number α. So for x ∈ Γ

ψ_y(x)/λ(x) = α_i T_y + h_y for y ∈ L_i, with numbers α_i = α_i(x).

*The functions g_i.* Let g_i(α) = Σ d_y log(α T_y + h_y), summed over L_i, where all αT_y + h_y are positive. If d is not 0 on L_i, g_i is strictly increasing: with χ = αT + h and ρ = χ/T, and because Bχ = d,

g_i'(α) = Σ_y (Bχ)_y T_y/χ_y = Σ k(y → y') T_y (ρ_y/ρ_y' - 1) ≥ Σ k(y → y') T_y log(ρ_y/ρ_y') = 0,

where the last sum is 0 because BT = 0. Equality would mean that ρ is constant on L_i, and then d = Bχ = 0 there. On Γ we have Σ g_i(α_i) = Σ_y d_y (y·log x - log λ) = 0.

*The numbers α_i determine x.* They fix (y - y')·log x for y, y' in the same component, so log x up to vectors orthogonal to S, and so x (as in (e)). If d = 0 on L_i, then ψ(x) is a multiple of T on L_i and these products are the same for all x. So the α_i of the components with d ≠ 0 ("active" components) are enough. With one active component,
g_1(α_1) = 0 fixes α_1. With two, α_2 is a function of α_1. In both cases Γ would be mapped continuously and one to one into a line, which is impossible for a closed curve. So there are at least three active components.

*Counting.* Every component has at least 2 complexes. If l ≥ 4, there are at least 8. If l = 3 and two components have at least 3 complexes, there are at least 3 + 3 + 2 = 8. It remains to exclude the case l = 3 where L2 and L3 have two complexes each, L_j = {p_j, q_j}. All three components are active.

*Two reversible reactions and one component.* The net flow k_j x^(p_j) - k_j' x^(q_j) is λ m_j with m_j ≠ 0; name the two complexes so that m_j > 0. Let r_j = k_j' x^(q_j) / (k_j x^(p_j)). Then 0 < r_j < 1 and x^(p_j)/λ = m_j / (k_j (1 - r_j)). Since s = s_1 + 1, the affine span of L1 is a hyperplane in y0 + S.
The vector q_j - p_j is not in S_1, because otherwise the relation between the S_i would not involve the third component, which would not be active. So the line through p_j and q_j meets this hyperplane in one point z_j = (1 + β_j) p_j - β_j q_j, and z_j = Σ γ_y y over L1 with Σ γ_y = 1.
Taking the product with log x and subtracting log λ gives on Γ

(1 - r_j) r_j^(β_j) = a positive continuous function of α_1 alone (j = 2, 3), (1)

and Σ g_i(α_i) = 0 becomes

r_2^(m_2) r_3^(m_3) = C exp(-g_1(α_1)). (2)

If α_1 were constant on Γ, then by (1) r_2 and r_3 could take only finitely many values, and Γ would be one point. So α_1 has on Γ a minimum α₋ and a maximum α₊ > α₋. Each value in between is taken at least twice, once on each of the two arcs between a point with α₋ and a point with α₊. Two different points with the same α_1 differ in r_2 and, by (2), also in r_3, in the
opposite direction. So the function (1 - r) r^(β_j) takes the same value at two different r. This needs β_j > 0; then it increases up to r = β_j/(β_j + 1) and decreases afterwards, so it takes each value at most twice. By (2), r_2 and α_1 determine r_3. So for each α_1 there are at most two points of Γ, and for α₋ < α_1 < α₊ there are exactly two, with r_2 = r₋ < r₊ at the one and r_2 = r₊ at the other; for r_3 it is the other way round.

Let κ = r₊/r₋ > 1 for r_2. The numbers r₋ and r₊ are the two solutions of (1), on either side of β_2/(β_2 + 1), so they and κ depend continuously on α_1. By (2) the quotient for r_3 is κ^μ with μ = m_2/m_3. From (1 - r₋) r₋^β = (1 - κ r₋)(κ r₋)^β we get r₋ = (κ^β - 1)/(κ^(β+1) - 1), and in the same way for r_3 with κ^μ. So the left side of (2) depends only on κ. Since g_1 is strictly increasing,
κ determines α_1. So κ is a continuous and one-to-one, hence strictly monotone, function of α_1 between α₋ and α₊.

But κ → 1 at both ends. Indeed, α₊ is taken at only one point of Γ. At most two points have this value, as above. Suppose there are two. Inside each of the two arcs between them α_1 is below α₊, so it goes down and comes back. Every value slightly below α₊ is then taken at least twice on each arc, four times in all, a contradiction. So for α_1 → α₊ the two points belonging to α_1 come together, and κ → 1. The same holds at α₋.
A strictly monotone function with values above 1 cannot tend to 1 at both ends. ∎

**Corollary.** *With only two substances deficiency 1 is not enough.* If E is infinite, s = 2 by Lemma 2, so there is no conservation law, and by Theorem 7 there are at least 8 complexes. But c = 1 + l + 2 and c ≥ 2l give l ≤ 3 and c ≤ 6.

## References

1. F. Horn, Necessary and sufficient conditions for complex balancing in chemical kinetics, Arch. Rational Mech. Anal. 49 (1972) 172-186.
2. M. Feinberg, Complex balancing in general kinetic systems, Arch. Rational Mech. Anal. 49 (1972) 187-194.
3. M. Feinberg, Chemical reaction network structure and the stability of complex isothermal reactors I. The deficiency zero and deficiency one theorems, Chem. Eng. Sci. 42 (1987) 2229-2268.
4. F. Horn, R. Jackson, General mass action kinetics, Arch. Rational Mech. Anal. 47 (1972) 81-116.
5. J. Milnor, Singular points of complex hypersurfaces, Annals of Mathematics Studies 61, Princeton University Press, 1968.
6. D. Sullivan, Combinatorial invariants of analytic spaces, in: Proceedings of Liverpool Singularities Symposium I, Lecture Notes in Mathematics 192, Springer, 1971, 165-168.
7. S. Peng, C. Deng, Y. Zou, R. Li, Weakly reversible mass-action systems have no nontrivial absolute concentration robustness (2026), [arXiv 2611.38052](https://arxiv.org/abs/2611.38052).
