# immanc 5.1

immanc tests whether an individual is an immigrant, or has recent immigrant
ancestry, using its genotypes at multiple loci. The test is described in:

> Rannala, B. and Mountain, J.L. (1997) Detecting immigration by using multilocus
> genotypes. *Proc. Natl. Acad. Sci. USA* 94:9197–9201.

To apply it you need genotypes at several loci for several individuals from each
of two or more populations. Ideally, but not necessarily, every individual is typed
at every locus. The method suits codominant markers such as allozymes,
microsatellites, restriction fragment length polymorphisms or SNPs. Loci are assumed
to be in linkage equilibrium. The power of the test depends on the number of loci,
the number of individuals sampled, and how genetically different the populations
are. immanc uses Monte Carlo simulation to estimate the significance and power of
each test; the number of replicates you choose sets their precision.

Release 5.1 is a modern C99 port of release 5.0 (October 1998). With the same data
and seed it reproduces release 5.0, apart from the bug fixes listed at the end.

## Download

Ready-to-run programs for macOS (Apple Silicon and Intel), Linux (x86_64) and
Windows (64-bit) are on the
[releases page](https://github.com/brannala/immanc/releases). Each download
includes this README and the example data. Or compile it yourself:

## Compiling

immanc is a single C file with no dependencies beyond the C library:

    make                 # builds ./immanc
    make test            # runs the test suite (needs python3)

or directly: `cc -std=c99 -O2 -o immanc src/immanc.c -lm`. It builds with gcc or
clang on Linux and macOS, and with MinGW-w64 gcc on Windows. The release builds
are made and tested on all three systems by `.github/workflows/build.yml`.

## Quick start

    ./immanc -i examples/example.txt -g 1 -d

`examples/example.txt` is a small data set (3 populations, 3 markers) in which
individual `a4`, sampled in popA, carries genotypes typical of popB.
`examples/example_output.txt` shows the result (`-g 1 -n 10000`): a4 is flagged as
an immigrant from popB (Alpha 0.0025, `**`) and as having a popB parent
(Alpha 0.011, `*`).

## Input file

One line per individual per marker, with five items separated by spaces or tabs:

    IndividualID  PopulationID  MarkerID  FirstAllele  SecondAllele

* Items must not contain spaces.
* Individual, population and marker names must be unique. Allele names need only
  be unique within a marker (allele `A` at marker 1 and allele `A` at marker 2 are
  unrelated).
* The order of the two alleles does not matter.
* Each individual belongs to one population and has at most one line per marker.
  An individual with no line for a marker is treated as untyped at that marker.
* Blank lines are ignored; lines starting with `%` are comments.
* Unix and Windows line endings both work.

Example (from `examples/example.txt`):

    % individual population marker allele1 allele2
    a1 popA L1 1 1
    a1 popA L2 x y
    a1 popA L3 p p
    b2 popB L1 2 3
    b2 popB L3 r r

## Running

    ./immanc -i FILE [options]

| option | meaning |
|---|---|
| `-i FILE` | input file; `-` reads standard input |
| `-o FILE` | output file (default: standard output) |
| `-g N` | test immigration 0 to N generations in the past (default 0, maximum 4); see MixGen below |
| `-n N` | Monte Carlo replicates per test (default 10000; 100 to 1,000,000) |
| `-a ALPHA` | significance level used for the power estimates (default 0.05) |
| `-s SEED` | random number seed, a positive integer (default 23, as in release 5.0); the same seed gives the same results |
| `-c TEXT` | a comment line to print at the top of the output |
| `-d` | print the data as read |
| `-q` | no progress messages (these appear only when output goes to a file) |
| `-h`, `-V` | help, version |

Recommended: first run with `-n 100 -d` to check that the data are read correctly
(the data printout lists every genotype, grouped by population), then run with at
least 10,000 replicates (`-n 10000` or more). Run time grows with the number of
replicates, individuals, populations, loci and generations.

Interactive mode: run `immanc` with no arguments to be asked the same questions as
in release 5.0, in this order: input file, output file (RETURN for the screen),
print data? (y/n), comment line (up to 100 characters), number of generations in
the past (0 = present generation only; 1 = also parents; 2 = also grandparents,
...), number of replications (minimum 100), and significance level for the power
tests (RETURN for 0.05). Answers can also be piped in from a file, one per line.

## Output

1. The comment line.
2. The data, if requested (`-d`), grouped by population; the order may differ from
   the input file.
3. The number of markers typed in both populations, for each pair of populations.
4. Power tables, one per generation: the estimated power of each possible test.
   Rows are the population sampled; columns the potential source population. The
   test of whether an individual from A has immigrant ancestors from B may have more
   or less power than the test of B against A; power depends on the heterozygosity
   within populations as well as the differentiation between them.
5. The test for each individual, against each other population as the possible
   source, for each generation:

| column | meaning |
|---|---|
| Individual | the individual tested |
| Sample | the population it was sampled in |
| Source | the population the individual or its ancestors may have come from |
| MixGen | *d*, how many generations ago the immigration is hypothesized: 0 = the individual itself immigrated; 1 = a parent immigrated (the individual is an F1 hybrid); 2 = a grandparent; ... |
| ObsRatio | log of the posterior probability ratio of the individual's genotype under "native to Sample" vs. "immigrant ancestry from Source", log λ (paper, eq. 16) for MixGen 0, log λ_d (eq. 19) otherwise. Small or negative values favour immigration. |
| Alpha | the significance level (p-value) of the test: the probability that a native of Sample has a ratio this small or smaller |
| Power* | the power of the test at the significance level set by `-a` |
| Markers | the number of markers used: those typed in the individual and in Source |
| (flag) | `*` the test is significant at the 5% level; `**` at the 1% level |

Each individual's genotype is included in the allele frequencies of its own sample.
Because each individual is tested against each possible source population and
generation, consider the number of tests made when judging significance.

## Changes from release 5.0

* **Windows (CRLF) input was misread.** The trailing carriage return made the second
  allele of every genotype a different allele from the first (`A` vs `A\r`), giving
  wrong allele counts and wrong results with no warning. Fixed.
* **Ties.** Different genotypes often have exactly the same likelihood ratio; summed
  in a different order they differ in the last bits, so release 5.0 counted ties
  with the observed ratio (Alpha) or the critical value (Power) inconsistently.
  Comparisons now treat values within a relative 1e-9 as equal.
* **Critical value for power.** Release 5.0 used the `n/(int)(1/alpha)`-th smallest
  simulated ratio. The 1998 binary truncated 1/0.05 to 19 (a 5.26% test), and any
  alpha whose reciprocal is not an integer was rounded down (alpha = 0.3 gave 0.333).
  Now the `floor(n*alpha)`-th smallest.
* Names are no longer truncated in the output (release 5.0 cut individual names
  to 8 characters and population names to 4).
* Malformed lines, duplicate individual/marker lines and individuals listed in two
  populations are reported (with line numbers) instead of crashing or being
  silently overwritten. No line-length limit; data can be read from standard input.
* Command-line options; normal exit (release 5.0 waited for `quit` and exited
  with status 8); up to 1,000,000 replicates (was 10,000).

Effect on results: in tests on simulated data with 10–15 loci, ObsRatio and Alpha
were identical to release 5.0 and Power changed by at most 0.02; in a small data
set with many tied ratios, Alpha changed by up to 0.16.

## Tests

* `tests/run_tests.sh` (`make test`): input handling, error messages, interactive
  mode, reproducibility, planted immigrants in simulated data, and Monte Carlo
  results checked against exact values from full enumeration
  (`tests/exact_check.py`).
* `tests/regress_release5.sh`: byte-for-byte comparison with the 1998 Linux binary
  (`immanc.5.tar.Z`; needs 32-bit x86 Linux libraries), using
  `make immanc-release5`, a test build that restores release 5.0's critical value
  and strict comparisons.

## Files

* `src/immanc.c`: the program.
* `examples/`: example input and output.
* `tests/`: test scripts and data.
* `original/1998/`: the unmodified release 5.0 source (recovered from 1998 backups).
* `immanc.5.tar.Z`, `immanc_inp.txt`: the 1998 Linux binary distribution and its
  example input file (Windows line endings, which release 5.0 misreads).

The random number generator is `ran1` from *Numerical Recipes in C* (2nd ed.),
as in release 5.0.
