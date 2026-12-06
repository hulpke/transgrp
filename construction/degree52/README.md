# Degree 52

There are 6520 transitive groups of degree 52. `run52.sh` constructs them
from scratch in about 21 minutes on six cores. The library data come from
the run whose logs are in `logs/`, made before `T52Simple` took twisted
strips into account (see family Q), together with the group of order
126157824 written by `new52.g`, which that run missed.

| Family | Condition | Groups |
| --- | --- | ---: |
| P | a system of blocks of size 2 | 3751 |
| T | no blocks of size 2, two blocks of size 26 | 2299 |
| F | no blocks of size 2 or 26, blocks of size 4 | 236 |
| Q | no blocks of size 2, 4 or 26, blocks of size 13 | 231 |
| primitive | | 3 |

The groups are constructed with the degree-50 routines, adapted to degree
4p for an odd prime p. Degree 52 is p = 13. The code also runs for p = 5:
`cmp20.g` (using `run4p.g`) constructs the transitive groups of degree 20
and compares them with the library.

Usage: `sh run52.sh out` in this directory runs the whole construction with
up to seven GAP processes at a time and writes `out/all_n52.g`.

## Case distinction

The nontrivial block sizes are 2, 4, p and 2p. Every imprimitive group is
counted in the first family of the table whose block size it admits.

The following fact is used repeatedly: if B is a block of G and D is a block
of the setwise stabilizer G_B acting on B, then D is a block of G.

## Family P

For a top H of degree m = 2p the groups are the transitive complements
modulo the kernel M in `V : H` with `V = F_2^m`, for all H-submodules M up
to the normalizer of H (`T52BinaryAff` in `sections52d.g`). Changes with
respect to `T50BinaryFast` of degree 50:

- The reduction by a normal subgroup N of H with `H^1(N, V/M) = 0` takes N
  as the normal subgroup of order a power of the odd prime p. For m = 25 the
  degree-50 code took the smallest prime divisor, which is p = 5; for m = 26
  that would be 2, where the first cohomology need not vanish.
- If `O_p(H) = 1`, N is the socle of H, provided V is semisimple for N and
  every point stabilizer of N has odd abelianization. Then `H^1(N, V) = 0`
  by Shapiro's lemma, and semisimplicity passes this to V/M and lets fixed
  points of V/M lift to V. The degree-50 code used this only for degree 25.
- Otherwise the complement classes are computed by linear algebra over F_2
  (`lincompl.g`): cocycle conditions from the relators of a presentation of
  H (Fox derivatives), modulo coboundaries. The presentation is taken from a
  smaller faithful permutation image of H. GAP's
  `ComplementClassesRepresentatives` in the permutation group `V : H` ran
  for hours on tops with first cohomology of dimension 4, or failed with a
  coset enumeration limit.
- Conjugacy of complements is fused through the affine action of the
  normalizer on `H^1(H, V/M) = F_2^e` (`T52AffineCoh` in `label.g`): codes of
  complements (as in `T50FuseCohomology`) are linear in the cocycle, and
  conjugation by a normalizing element maps them affinely. Each generator
  needs e+1 evaluations instead of 2^e, and the orbits on F_2^e are computed
  with vectors.

A group can have several pair systems. They correspond to the involutions
of the centralizer of G in the symmetric group, since that centralizer is
semiregular. G is constructed once for every orbit of its normalizer on
these involutions. `label.g` removes the repetitions without conjugacy
search: for every involution c it brings G into the standard form for c
with top exactly `TransitiveGroup(26, i)`, moves its kernel to a fixed orbit
representative under the normalizer of the top, and determines the orbit of
its complement class under the affine action. This identifies the
constructed group conjugate to (G, c); a group is kept if its own label is
the smallest. In degree 52, 1168 of the 4472 constructed groups have
several pair systems; they represent 447 groups, so 721 are removed.

## Family T

The kernel K has the two blocks as orbits, and its action L on one block is
transitive of degree 26. If L has blocks of size 2, these are blocks of G by
the fact above, so G is in family P. Hence only the 57 groups L of degree 26
without blocks of size 2 are needed (`T50TwoBlocks`). This gives the groups
with exactly one system of two blocks.

Two different systems of two blocks intersect in a system of four blocks of
size 13. The action on these four blocks has two systems of blocks of size
2, so it is V_4, the only transitive group of degree 4 with more than one
such system. The system of blocks of size 13 is unique, since a block of
size 13 cannot meet 13 different blocks when there are only four. So these
groups are constructed directly as groups with top V_4 on four blocks of
size 13 (`T52TwoBlocksMulti`), each once, with local groups as in family Q
below.

`selfdual.g` uses `NormalSubgroupsCalc` instead of `NormalSubgroups`: the
CRISP method fails on some solvable groups of degree 26 because of an error
in GAP's `ElementaryAbelianSeries` for lists of subgroups.

## Family F

The local group is A_4 or S_4: a local group with blocks of size 2 would give
blocks of size 2 of G by the fact above. So G lies in `AGL(2,2) wr H`. Its
image R in `GL(2,2) wr H = S_3 wr H` acts transitively on the 3p nonzero
vectors, with a system of p blocks of size 3; the groups R are taken from
the library of degree 3p (306 groups of degree 39). For each R and each
R-submodule M of `F_2^(2p)` the complements are computed as above. If
`O_3(R ∩ S_3^p)` is nontrivial it has no fixed points on V/M, so the first
cohomology vanishes and the split extension is the only class. Conjugacy is
fused by the normalizer of R in `S_3 wr S_p`.

## Family Q

The top acts on 4 blocks without blocks of size 2, so it is A_4 or S_4. The
kernel is nontrivial since 52 does not divide 24, and the system is unique
by the argument for family T. For affine local groups the degree-50 routine
`T50Affine` applies unchanged except that, since p does not divide the order
of the top, all normal subgroups of the base extension are used. For the
nonabelian socles A_13 and PSL(3,3), by Scott's lemma the last term of the
derived series of the kernel is a product of diagonal strips. For A_13 the
degree-50 routine `T50SimpleCase` applies. For T = PSL(3,3) the normalizer
in S_13 is T itself, so the outer automorphism of T (exchanging the actions
on points and on lines) is not induced by a permutation of a block. A strip
is therefore a subgroup {(t^beta_i)_i : t in T} where only the classes of
the automorphisms beta_i in Out(T) = C_2 matter, normalized to the identity
on the first block of the strip. `T52Simple` runs over the strip partitions
invariant under the top, up to its normalizer, and over these twist
patterns; a pattern either is compatible with the top, and then gives
exactly one group (the base meets the normalizer of the kernel only in the
kernel, as T has trivial centre), or no group. For the tops A_4 and S_4 only
the untwisted pattern is compatible. For the top V_4 (family T), apart from
T^4.V_4 only the partition into two pairs of blocks with both strips twisted
gives a group without blocks of size 2, of order 126157824.

## Normalizers

For nonsolvable groups R the normalizer in the symmetric group is computed
through Aut(R) (`T52NormalizerSym`): an automorphism is induced by a
permutation if and only if it maps a point stabilizer to a conjugate, and the
kernel of `N(R) -> Aut(R)` is the centralizer. `Normalizer(SymmetricGroup(39),
R)` did not finish for R = PSL(3,3), and the degree-50 routine
`T50FullNormalizer` did not finish for S_13 acting on 26 points.
