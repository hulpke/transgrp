# Construction of the transitive groups of degrees 49 to 53

This directory documents how the groups of degrees 49 to 53 in
`data/trans49*.grp` to `data/trans53*.grp` were obtained. It is not needed
to use the library. The groups were computed with GPT-6 Luna and Claude
Opus 5.5 on the initiative of Stefanos Aivazidis and Benjamin Sambale.

| Degree | Imprimitive | Primitive | Total |
| --- | ---: | ---: | ---: |
| 49 | 505 | 40 | 545 |
| 50 | 15518 | 9 | 15527 |
| 51 | 243 | 2 | 245 |
| 52 | 6517 | 3 | 6520 |
| 53 | 0 | 8 | 8 |

All computations used GAP 4.16.1 with TransGrp 3.6.5 and PrimGrp 4.0.3.

## Degrees 49 and 50

The GAP sources are in `degree49/` and `degree50/`, the logs of the
original runs in their `logs/` subdirectories.

Degree 49 follows the classification of groups of prime-square degree by
Dobson and Witte. Run `sh run_all.sh` in a copy of `degree49/` with
subdirectories `data/` and `logs/`; this takes about one minute.

Degree 50 is split by block systems: blocks of size 2, two blocks of
size 25, minimal blocks of size 5, minimal blocks of size 10, primitive.
The scripts expect the layout of the original computation:

```sh
mkdir -p run/output/transitive50/data run/output/transitive50/logs
cp degree50/*.g run/output/transitive50/
cd run
gap -q output/transitive50/run_construct.g
gap -q output/transitive50/verify_saved50.g
```

`run_construct.g` ends with `assemble50.g`. A full run takes about one hour.

## Degree 51

`degree51/threep.g` constructs the transitive groups of degree 3p for a
prime p > 3. An imprimitive group of degree 3p has three blocks of size p
or p blocks of size 3. With three blocks of size p, the local group is
affine, `AGL(1,p)` or a subgroup containing the translations, or has a
nonabelian simple socle. With blocks of size 3 and no blocks of size p,
the group lies in `S_3 wr H` for a transitive group `H` of degree p.
`run51.g` builds the 245 groups in about 15 seconds.

`degree51/distinct51.g` shows that the 245 groups `TransitiveGroup(51,i)`
are pairwise not conjugate in S_51: invariants of the action separate all
but six pairs, and `IsConjugate` decides these (log in `degree51/logs/`).
`degree51/test15_39.g` applies the same code to p = 5, 7, 11, 13 and
compares the results with the library: degrees 15, 21, 33 and 39 give
104, 164, 162 and 306 groups, each in bijection with the library.

## Degree 52

See `degree52/README.md`.

## Degree 53

Since 53 is prime, the transitive groups are the primitive groups.
`TransitiveGroup(53,i)` is the group `PrimitiveGroup(53,i)` (with a smaller
generating set); both lists are ordered by size, and the eight orders are
distinct.

## Further checks

`checks/check18.g` runs the complete degree-50 pipeline for degree
18 = 2*3^2, with the same case distinction. It gives the 983 transitive
groups of degree 18, in bijection with the library.

`checks/check49.g` constructs the groups of degree 49 a second time, with
the degree-50 routines for blocks of size 7 instead of the Dobson-Witte
classification. It also gives 545 groups.

## Conversion to the library format

`conversion/props.g` computes the stored properties of every group
(order, primitivity, transitivity, sign, orbits on 2-sets, 2-tuples and
3-sets) and tests minimal transitivity. The answer "not minimal" is only
given with a proper transitive subgroup as witness, the answer "minimal"
only after checking all classes of maximal subgroups. Groups of order
above 10^8 without a witness from the fast tests are left "open". For
degrees 52 and 53, `conversion/prep52.g` writes the input files.

`conversion/open_cases.g` decides these open groups: 71 for degrees 49 to
51 (69 of degree 50, 2 of degree 51) and 368 of degree 52. It first looks
for a witness: for a block system with kernel K, the normalizer of a Sylow
p-subgroup of K if the block size p is prime, and K together with Sylow
subgroups for the primes dividing the number of blocks. Otherwise it
checks all classes of maximal subgroups. Results and logs are
`open_cases_result.g`, `open_cases.log` (degrees 49 to 51) and
`open_cases_result52.g`, `open_cases52.log` (degree 52; run with
`CONV_DEGREES:=[52,53]` and `CONV_OPEN:="open_cases_result52.g"`).

`conversion/assemble.g` sorts the groups by order, ties by the
construction index, and writes the data files with `PrintTransGrps` from
the file `splittrans` of this repository. It also writes the indices of
the minimally transitive groups, which were appended to
`data/transminimals.grp`: 2 of degree 49, 86 of degree 50, 4 of degree 51,
463 of degree 52 and 1 of degree 53. `conversion/index49.csv` to
`index53.csv` give the correspondence between library indices and
construction indices (for degree 52 the position in `all_n52.g` of the
run of `run52.sh` described in `degree52/README.md`, and 6520 for the group
written by `degree52/new52.g`, whose properties `conversion/add52.g`
computes; for degree 53 the index in PrimGrp).
