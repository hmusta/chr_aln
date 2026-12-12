import argparse
import glob
import os
import re
import shutil
import subprocess
import tempfile

import numpy as np

import plot_complexity as pc

# For each of a few alphas of the entropy of chr_aln (see helpers_seq_enc.h), what the
# score models are with it, and how close the entropy per base that chr_aln has is to
# the collision entropy of the source. The alpha is a constant of helpers_seq_enc.h, so for
# each one, the sources are copied to a directory of their own, with the alpha changed
# there, and print_score_model.cpp is compiled with them. The sources themselves are
# not changed

script_dir = os.path.dirname(os.path.abspath(__file__))
repo_dir = os.path.dirname(script_dir)
alpha_line = re.compile(r"^static constexpr long double alpha = [^;]*;$", re.MULTILINE)


# The compiler that the release build has, or the one of CXX, or c++
def get_compiler():
    cache = os.path.join(repo_dir, "build", "CMakeCache.txt")
    if os.path.exists(cache):
        for line in open(cache):
            if line.startswith("CMAKE_CXX_COMPILER:"):
                return line.split("=", 1)[1].strip()

    return os.environ.get("CXX", "c++")


# What print_score_model.cpp prints with this alpha, as name: value
def get_score_model(alpha, compiler):
    with tempfile.TemporaryDirectory() as tmp:
        for path in glob.glob(os.path.join(repo_dir, "*.h")) + glob.glob(os.path.join(repo_dir, "*.hpp")):
            shutil.copy(path, tmp)

        for name in ("chaining_score_model.cpp", "helpers.cpp"):
            shutil.copy(os.path.join(repo_dir, name), tmp)

        header = os.path.join(tmp, "helpers_seq_enc.h")
        text = open(header).read()
        text, num_lines = alpha_line.subn(f"static constexpr long double alpha = {alpha!r};", text)
        assert num_lines == 1, "helpers_seq_enc.h has no one line with alpha in it"
        open(header, "w").write(text)

        program = os.path.join(tmp, "print_score_model")
        subprocess.run([compiler, "-std=gnu++20", "-O1", "-DNDEBUG", "-Wno-psabi", f"-I{tmp}",
                        os.path.join(script_dir, "print_score_model.cpp"),
                        os.path.join(tmp, "chaining_score_model.cpp"), os.path.join(tmp, "helpers.cpp"),
                        "-o", program], check=True)
        output = subprocess.run([program], check=True, capture_output=True, text=True).stdout

    return dict(line.split("\t") for line in output.splitlines())


# How far the entropy per base that chr_aln has with each of alphas is from the collision
# entropy of the source, as the mean over the GC contents, in bits per base, and the
# entropies per base of both
def get_rates(alphas, gcs=tuple(range(0, 51, 5))):
    collision = np.array([pc.get_collision_entropy(gc) for gc in gcs])
    rates = np.array([[pc.get_chr_aln_rate(gc, alpha) for gc in gcs] for alpha in alphas])
    return np.abs(rates - collision).mean(axis=1), rates, collision


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("alphas", nargs="*", type=float, default=[1, 2.63])
    args = parser.parse_args()

    compiler = get_compiler()
    models = [get_score_model(alpha, compiler) for alpha in args.alphas]
    gcs = tuple(range(0, 51, 5))
    errors, rates, collision = get_rates(args.alphas, gcs)

    rows = [("mk (connection model)", lambda m, i: f"{float(m['mk']):.3f}"),
            ("X", lambda m, i: m["X"]),
            ("O1, E1", lambda m, i: f"{m['O1']}, {m['E1']}"),
            ("O2, E2", lambda m, i: f"{m['O2']}, {m['E2']}"),
            ("IO", lambda m, i: m["IO"]),
            ("MaxPenaltyJump", lambda m, i: m["MaxPenaltyJump"]),
            ("GapModelSwitchLen", lambda m, i: m["GapModelSwitchLen"]),
            ("mean error from the collision entropy (bits per base)", lambda m, i: f"{errors[i]:.3f}")]
    rows += [(f"entropy per base at GC {gc}% (collision {collision[g]:.3f})", lambda m, i, g=g: f"{rates[i, g]:.3f}")
             for g, gc in enumerate(gcs) if gc in (0, 20, 50)]

    print("| | " + " | ".join(f"alpha = {alpha:g}" for alpha in args.alphas) + " |")
    print("|---|" + "---|" * len(args.alphas))
    for name, get_value in rows:
        print(f"| {name} | " + " | ".join(get_value(m, i) for i, m in enumerate(models)) + " |")
