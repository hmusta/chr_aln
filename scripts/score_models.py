import concurrent.futures
import os
import pickle
import re
import sys

import numpy as np

import compare_alphas as ca

# The score models of chr_aln for the alphas that the plots need, which are compiled once
# into path, and loaded from it by the plots (make score_models.pkl), as compiling them
# takes most of the time that the plots take otherwise. These are the alphas of the
# curves of plot_alpha.py, and the alpha of helpers_seq_enc.h, which plot_alpha_kmask.py
# fits. A score model is what print_score_model.cpp prints with the alpha, as
# compare_alphas.py has it.

path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "score_models.pkl")

# the alphas of the curves of plot_alpha.py, in steps of a power of 2, which take in the
# one that chr_aln has. Under the least of these, the curves are much the same
plot_alphas = 2.0**np.arange(-3, 4)

# how many are compiled and run at once: each run makes the tables of the entropy, which
# are a few hundred MB
num_workers = 4

chr_aln_alpha_line = re.compile(r"^static constexpr long double alpha = ([^;]*);$", re.MULTILINE)


# the alpha of helpers_seq_enc.h
def get_chr_aln_alpha():
    with open(os.path.join(ca.repo_dir, "helpers_seq_enc.h")) as file:
        found = chr_aln_alpha_line.findall(file.read())

    assert len(found) == 1, "helpers_seq_enc.h has no one line with alpha in it"
    return float(found[0].rstrip("Ll"))


# the alphas that there are score models for
def get_alphas():
    return sorted({float(alpha) for alpha in plot_alphas} | {get_chr_aln_alpha()})


# The score models, as path has them: for each alpha, its score model
def load():
    if not os.path.exists(path):
        raise FileNotFoundError(f"{path} is not there: run make score_models.pkl")

    with open(path, "rb") as file:
        return pickle.load(file)


# The score model with alpha: from models, which are those of path unless they are given,
# or compiled if it is not there, which is said, as it takes a while
def get_score_model(alpha, models=None):
    models = load() if models is None else models
    if alpha in models:
        return models[alpha]

    print(f"no score model for alpha {alpha:g} in {path}, so it is compiled", file=sys.stderr)
    return ca.get_score_model(alpha, ca.get_compiler())


if __name__ == "__main__":
    alphas = get_alphas()
    compiler = ca.get_compiler()
    with concurrent.futures.ThreadPoolExecutor(max_workers=num_workers) as executor:
        models = dict(zip(alphas, executor.map(lambda alpha: ca.get_score_model(alpha, compiler), alphas)))

    # into a file of its own first, so that path is never half written
    with open(path + ".tmp", "wb") as file:
        pickle.dump(models, file, protocol=pickle.HIGHEST_PROTOCOL)
    os.replace(path + ".tmp", path)
