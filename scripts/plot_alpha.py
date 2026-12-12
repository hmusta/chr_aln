import itertools
import math

import matplotlib.pyplot as plt
import numpy as np

import plot_complexity as pc
import score_models as sm
import simulate as sim

# The entropy per base that chr_aln has for a random sequence over its GC content, with a
# curve for each alpha. The curve is what chr_aln has per base once
# there are entropy_k bases before it, exactly: the expected -log2 of the kernel of
# those bases, over all that they can be. The shading is where the middle 95% of the
# mean over a sequence of seq_len bases is, from the random sequences of simulate.py.
#
# The kernel of the bases before a base is only of how many of each nucleotide there
# are among them, so a sequence is the number of bases of each such count, and its mean
# for each alpha is the dot product of that with the entropy of each count.

gcs = sim.gcs
seq_len = sim.seq_len
# the alphas of the curves, which score_models.py has the score models of
alphas = sm.plot_alphas


# -log2 of the kernel of each count, for each alpha, as kernels_kmer has it: a row for
# each count of simulate.py, and a column for each alpha, which are the ones above unless
# they are given
def get_count_entropies(entropy_alphas=None):
    entropy_alphas = alphas if entropy_alphas is None else np.asarray(entropy_alphas, dtype=float)
    num_bases = sim.counts.sum(axis=1, keepdims=True)[:, :, None]
    probs = ((entropy_alphas[None, None, :] * pc.alph_prob + sim.counts[:, :, None])
             / (entropy_alphas[None, None, :] + num_bases))
    return -np.log2((probs**2).sum(axis=1))


# The probability of each count of simulate.py of the entropy_k bases before a base, in a
# random sequence with GC content gc%
def get_count_probs(gc):
    probs = pc.get_base_probs(gc)
    count_probs = np.zeros(sim.radix**len(pc.alph))
    for context in itertools.product(range(len(pc.alph)), repeat=pc.entropy_k):
        index = sum(sim.radix**c for c in context)
        count_probs[index] += math.prod(probs[pc.alph[c]] for c in context)

    return count_probs[sim.columns]


if __name__ == "__main__":
    count_entropies = get_count_entropies()
    count_hists = sim.load()["count_hists"]

    # for each GC content, what chr_aln has with each alpha, and the ends of the shading
    rates = np.array([get_count_probs(gc) @ count_entropies for gc in gcs])
    means = count_hists @ count_entropies / seq_len
    lows, highs = np.percentile(means, [2.5, 97.5], axis=1)

    # mk, the score of a match in the connection model, and M and X, the integer match and
    # mismatch scores of the ScoreModel that is fitted to it, from chr_aln compiled with
    # each alpha (score_models.py)
    score_models = sm.load()
    models = [sm.get_score_model(float(alpha), score_models) for alpha in alphas]
    # M is the same for all, so it is over them, in the header of the legend
    match_scores = {model["match_s"] for model in models}
    assert len(match_scores) == 1, f"the alphas have different match scores: {match_scores}"
    match_score = match_scores.pop()

    # On the left, the entropies per base. On the right, the same over what chr_aln has with
    # that alpha at the highest GC content, so that how much of it is left at a lower GC
    # content is on the same scale for each alpha
    fig, (ax, scaled_ax) = plt.subplots(1, 2, figsize=(14, 4.8))
    # from light for the least alpha to dark for the most
    colors = plt.cm.Blues(np.linspace(0.4, 1, len(alphas)))
    for a, (alpha, color, model) in enumerate(zip(alphas, colors, models)):
        for panel, scale in ((ax, 1), (scaled_ax, rates[-1, a])):
            panel.fill_between(gcs, lows[:, a] / scale, highs[:, a] / scale, color=color, alpha=0.3, linewidth=0)
            panel.plot(gcs, rates[:, a] / scale, color=color, linewidth=2,
                       label=f"$\\alpha$ = {alpha:g}, $\\bar M_k$ = {float(model['mk']):.2f}, $X$ = {model['mismatch_s']}")

    for panel in (ax, scaled_ax):
        panel.set_xticks(gcs[::2], [f"{gc}%" for gc in gcs[::2]])
        panel.set_xlim(gcs[0], gcs[-1])
        panel.set_xlabel("GC content")
        panel.grid(color="#e6e6e6", linewidth=0.8)
        panel.set_axisbelow(True)
        panel.spines[["top", "right"]].set_visible(False)

    ax.set_ylim(0, math.log2(len(pc.alph)) * 1.05)
    ax.set_ylabel("chr_aln: entropy per base (bits)")
    # the most alpha first, as the curves are from the most alpha down
    handles, labels = ax.get_legend_handles_labels()
    # in the right panel, which has room under its curves where the left has none, for both
    scaled_ax.legend(handles[::-1], labels[::-1], loc="lower right", frameon=False,
                     title=f"shading: 95% of means over {seq_len} bases ($M$ = {match_score})")
    # from 0.4, for room for the legend under the curves, up to over the most shading
    scaled_ax.set_ylim(0.4, (highs / rates[-1]).max() + 0.01)
    scaled_ax.set_ylabel(f"chr_aln: entropy per base,\nover that at GC content {gcs[-1]}%")
    fig.tight_layout()
    fig.savefig(__file__.replace(".py", ".pdf"))
    fig.savefig(__file__.replace(".py", ".svg"))
