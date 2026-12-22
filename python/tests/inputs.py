# -----------------------------------------------------------------------------
# File:    python/tests/inputs.py
# Paper:   Gauran, Park, Rattsev, Peterson, Kann, Park (2022). Ann. Appl. Stat.
#          16(3):1459-1475.
# Purpose: Small inputs shared by the tests: a simulated data set, the state of
#          a chain, short sampler settings, and the domains the tests read
#          (the six of the paper when their files are there, made-up ones in
#          the same layout otherwise).
# Usage:   python -m pytest python/tests/inputs.py
# -----------------------------------------------------------------------------
import os

import numpy as np

from localfdr.real_data import DOMAINS
from localfdr.setup import PATHS, has_domains

SETTING = {"run": "run0219", "setting": 17, "N": 100, "eta": 0.4, "lambda": 2.0, "theta": 0.3,
           "pi0": 0.8, "f1": "binomial", "C": 5}

# Short chains for the tests (the paper: 5000 and 1000, 10000 and 1000).
SHORT = {"alpha": 0.05, "replications": 1000, "sim_draws": 150, "sim_burn": 60,
         "real_draws": 120, "real_burn": 40, "real_seed": 1234,
         "real_gamma": {"NP": 1.5, "SP": 0.02, "P": 0.5, "GP": 0.5},
         "figS2_seed": 1439, "figure_size": 7}

# Counts: a null part near zero and a well-separated part.
COUNTS = np.array([0] * 30 + [1] * 14 + [2] * 8 + [3] * 4 + [4] * 2 + [5]
                  + [14, 15, 15, 16, 16, 16, 17, 17, 18, 20], dtype=float)


def state(U, **changes):
    """State of a chain at its start for U distinct counts."""
    s = {"eta": 0.5, "lambda": 2.0, "theta": 0.25, "pi0": 0.5, "xi": 1.0, "delta": 1.0, "nu": 0.5,
         "tau": 1.0, "psi_sp": np.full(U, 1 / 50), "psi_np": np.full(U, 1 / 50)}
    s.update(changes)
    return s


# Two made-up domains (the counts of tests/testthat/helper-inputs.R: made1 of
# DOMAIN_COUNTS and MADE_UP_DOMAIN, 93 positions like cd00083). The tests read
# them in place of the protein domain files when those are not there: the
# files are not included in the repository.
MADE_UP_DOMAINS = {
    "made1": [0] * 30 + [1] * 12 + [2] * 6 + [3, 3, 14, 15, 15, 17],
    "made2": [0] * 50 + [1] * 25 + [2] * 10 + [3, 3, 3, 4, 4, 6, 9, 12],
}


def write_domain_file(folder, domain, counts):
    """Write a made-up domain file in the layout of data/domains/: the number
    of positions, then position:count:mutations from position 0 on.

    Returns: the path of the file.
    """
    path = os.path.join(str(folder), domain + ".txt")
    lines = [str(len(counts)), "0:0:"] + [f"{i}:{c}:m{i}" for i, c in enumerate(counts, start=1)]
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")
    return path


def domains_for_tests(folder):
    """Folder and names of the domains the tests read.

    Parameters: folder (a temporary folder for the made-up files).
    Returns: (folder, names): data/domains/ (or LOCALFDR_DOMAINS) and the six
    domains of the paper when their files are there; otherwise the folder
    given, with the two made-up domains written to it. In both cases the
    second domain (cd00083 or made2) is the one the chain tests use.
    """
    if has_domains(PATHS["domains"]):
        return PATHS["domains"], tuple(DOMAINS)
    for name, counts in MADE_UP_DOMAINS.items():
        write_domain_file(folder, name, counts)
    return str(folder), tuple(MADE_UP_DOMAINS)
