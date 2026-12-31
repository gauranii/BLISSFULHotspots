# BLISSFULHotspots: <ins>B</ins>ayesian <ins>L</ins>ocal fdr <ins>I</ins>n <ins>S</ins>parse <ins>S</ins>ettings <ins>F</ins>or <ins>U</ins>ncovering <ins>L</ins>andscapes of Hotspots

**When a protein domain has fewer than 200 positions, how many mutations at one position is too many to be chance? A Bayesian local false discovery rate that estimates the cutoff from sparse counts.**

[![CI](https://github.com/gauranii/BLISSFULHotspots/actions/workflows/ci.yml/badge.svg)](https://github.com/gauranii/BLISSFULHotspots/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

Code for

> Gauran, I. I. M., Park, J., Rattsev, I., Peterson, T. A., Kann, M. G., and
> Park, D. (2022). Bayesian local false discovery rate for sparse count data
> with application to the discovery of hotspots in protein domains. *Annals of
> Applied Statistics* 16(3):1459-1475.
> [doi.org/10.1214/21-AOAS1551](https://doi.org/10.1214/21-AOAS1551)

One command rebuilds the tables and figures, checks them against the paper
and runs the tests (needs [Nix](https://nixos.org) with flakes):

```sh
nix flake check
```

Table 3 and Figure 1 need the protein domain data, which are not included in
this repository; without them these two are skipped (see [Data](#data)).

To cite, see [Citation](#citation). The code is under the MIT License.

## The idea

The method finds the unusually large counts in a sparse vector of counts, for
example the positions of a protein domain that carry more mutations than the
rest (hotspots). The counts follow a two-group mixture: a zero-inflated
generalized Poisson (ZIGP) null and an alternative that starts above an
unknown cutoff. `bayes_local_fdr()` in `R/bayes_fdr.R` samples the posterior
by Gibbs sampling and returns the local false discovery rate of every count;
the alternative can be nonparametric (NP), semiparametric (SP), Poisson (P)
or generalized Poisson (GP). `R/eb_fdr.R` holds the empirical Bayes methods
the paper compares it with. The paper studies the method in simulations and
on six protein domains.

```r
source("R/setup.R")
# needs the protein domain files in data/domains/ (see Data)
x <- read_domain("cd00083", PATHS$domains)$counts   # mutation counts of 93 positions
set.seed(1234)
fit <- bayes_local_fdr(x, model = "NP", gamma = 1)
data.frame(count = fit$values, positions = fit$frequency, fdr = round(fit$fdr, 3))
eb_rejections(x, level = 0.05)                      # the empirical Bayes count
```

## What this repository does

It rebuilds every table and figure of the paper and its supplement that
comes from code (Tables 1 to 3, Figure 1, Figures S1 to S3; Figure 2 shows a
protein structure and has no code) and checks each one against the published
paper. The simulation tables and figures read the archived summaries of the
original runs; everything else is recomputed.

The code exists twice, in R (`R/`, `scripts/`) and in Python (`python/`; the
Python package is `localfdr`). The Python version is an independent second
implementation, a check of the paper's numbers: it gives the same numbers as
R, cell by cell for the tables and mark by mark for the figures, so the
results do not depend on one language or one set of libraries. A third
version, `rcpp/`, is the R code with its sampler written in C++: it gives
the same output files as R, byte for byte, 9 to 17 times faster. A Nix flake
pins R, Python and every package, so the checks run the same way on any
machine.

## Running

With [Nix](https://nixos.org) (flakes enabled), from the repository root:

```sh
nix run .#table3        # one output: table1 to table3, fig1, figS1 to figS3
nix run .#all           # every output, in R
nix run .#py-table3     # the same output from the Python code (py-all for every one)
nix run .#rcpp-table3   # the same output from the Rcpp code (rcpp-all for every one)
nix flake check         # build everything, compare with the paper and R with Python and Rcpp, run the tests
nix run .#help          # every command
```

Table 3 and Figure 1 (`table3`, `fig1`) need the protein domain files in
`data/domains/` (see Data). Without them these two commands stop with a
message, and `all`, `py-all`, `rcpp-all` and `nix flake check` skip them.
`nix flake check` reads only the files tracked by git, so it always skips
them. With the files in place, rebuild and check everything with
`nix develop -c bash checks/run_checks.sh`.

Tables go to `results/` (csv) and figures to `figures/` (pdf), named after
the paper. `checks/RESULTS.md` records the comparison with the paper,
`checks/PYTHON.md` and `checks/RCPP.md` the comparison of R with Python and
with Rcpp. Every function in R, Python and C++ has unit tests, and GitHub
runs `nix flake check` on every push.

## Data

- **Protein domain mutation counts** (`data/domains/<domain>.txt`, one file
  for each of the six domains cd00054, cd00063, cd00083, cd00590, smart00179
  and smart00209): the number of mutations at each position of the domain.
  These counts are not included in this repository. They were provided by
  Maricel Kann's laboratory (University of Maryland, Baltimore County). The
  paper describes them as from the Domain Mapping of Disease Mutations
  database (DMDM; Peterson et al. 2010, *Bioinformatics* 26(19):2458-2459).
  The files cannot be shared here. With the six files
  in `data/domains/`, every output can be rebuilt, including the full
  comparison with the paper. The files can also be kept in another folder:
  set `LOCALFDR_DOMAINS` to that folder.
- **Simulation study**: the summaries of the original runs are archived in
  `archive/simulation_summaries.csv`; `--rerun` recomputes them.

## More detail

[`docs/DETAILS.md`](docs/DETAILS.md) has the file layout, every output with
its script, input and check, run times, the tests, the Rcpp version, the
data and the pinned software versions.

## Citation

Please cite the paper when you use this code:

```bibtex
@article{gauran2022bayesian,
  author  = {Gauran, I. I. M. and Park, J. and Rattsev, I. and Peterson, T. A. and Kann, M. G. and Park, D.},
  title   = {Bayesian local false discovery rate for sparse count data with application to the discovery of hotspots in protein domains},
  journal = {Annals of Applied Statistics},
  volume  = {16},
  number  = {3},
  pages   = {1459--1475},
  year    = {2022},
  doi     = {10.1214/21-AOAS1551}
}
```

`CITATION.cff` holds the same reference, so GitHub shows it under "Cite this
repository".

## License

The code is under the MIT License ([LICENSE](LICENSE)). The files in
`archive/figures/` are figures of the published article (© Institute of
Mathematical Statistics, 2022), kept here for comparison; the MIT License does
not cover them. The protein domain counts are not part of this repository
(see Data).
