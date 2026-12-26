# How big a triangle can you cover? Programs and certificates

In this folder "the paper" means the complete proof, `../proof/covering-proof.pdf`. Numbers of lemmas and propositions are those of that text.

These files belong to the paper "How Big a Triangle Can You Cover? Exact Answers for 6 and 7 Triangles and for 11 to 14 Discs". Licence: MIT.

    ./verify.sh WORKDIR          # everything, 1 to 2 hours on 4 cores
    ./verify.sh WORKDIR quick    # the same, but with the stored lists for 12, 13 and 14 discs, about 5 minutes

Needed: Linux with bash, GNU g++ (C++17), Python 3 and the Python package `mpmath`, installed so that `python3 -I` finds it. Lemma and section numbers in these files are those of the complete proof (`proof/`). The last line must be `VERIFY: ALL OK`. The outputs are in `results/`. `verify.txt`, `damaged.txt` and `triangles.txt` belong to our last full run. After it some checks and more tests with damaged files were added. In the two programs that make the lists nothing but comments was changed. `verify_quick.txt` is a quick run of the present programs. The two runs may use the same WORKDIR.

## Triangles covering a triangle (`triangles/`)

| file | what it is |
|---|---|
| `tables/n6_first.txt`, `n7.txt` | the weighted points of the proof |
| `tables/n6_second.txt` | another table for 6 triangles, total weight 315 (not needed) |
| `tables/n3_known.txt`, `n5_known.txt` | tables for two known cases, as a test |
| `coverings.txt` | the coverings of side 7/3 and 5/2 |
| `check_a.py`, `check_b.cpp` | two programs for the same statements, which share only the input files |
| `run.sh` | all runs, with tests that must fail |

## Discs covering a triangle (`discs/`)

| step | first program | second program |
|---|---|---|
| the list of types is complete (Lemmas 10 and 11) | `lists_a.cpp` | `lists_b.cpp` |
| all types but one have a larger radius (Lemma 9) | `certificates_a.py` | `certificates_b.cpp` |
| lower end for the last type, 40 decimals (Lemma 9) | `certificates_a.py` | `certificates_c.py` |
| the last type is the one in the list, its exact value, and which discs are fixed (Lemmas 12 and 13) | `exact_a.py` | `exact_b.py` |
| the discs cover the triangle, upper end | `covering_a.py` | `covering_b.py` |

`make_certificates.cpp` and the files in `making/` found the certificates. Nothing in them has to be trusted. `damaged.sh` plants errors in the files and programs and checks that they are noticed.

`certificates/`: for n = 11, 12, 13, 14

- `typesN.txt.gz`: the types that Lemma 10 does not exclude, one word per line, and the number of different words under the six ways to name the sides.
- `certN.txt.gz`: one certificate per line: line number of the type, then two whole numbers for each rod. For 14 discs these certificates take 380 MB. `verify.sh` makes them again with `make_certificates.cpp`, in less than a minute, and the checkers test what it made.
- `nN_type.txt`: the last type.
- `nN_low.txt`: its certificate for the lower end.
- `nN_bounds.txt`: both ends.
- `nN_optimum.json`: the solution of the equations to 60 decimals.
- `nN_up.json`: centres as fractions.

Coordinates: (u, v) means u e1 + v e2 with e1 = (1, 0) and e2 = (1/2, sqrt(3)/2).
