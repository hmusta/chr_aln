import math

import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import numpy as np

import plot_complexity as pc
import simulate as sim

# How long the context of the entropy of chr_aln (entropy_k in helpers_seq_enc.h) should
# be, from runs of random sequence with a GC content in random sequence. chr_aln has -log2 of the kernel of
# the bases before a base for it, and the kernel is of how many of each nucleotide they
# have. With more of them, the kernel is closer to that of the source that the bases are
# from, but a run that is shorter than the context has bases from around it in its
# contexts, and the bases after a run have bases of the run in theirs. For each length
# of the context and of the run, and each GC content of the run, this has the mean
# entropy per base in the run, over that of random sequence, which the lower it is the
# better the run is told apart from random sequence.
# A run is in flank random bases on each side, and these are random with all four
# nucleotides as likely, as in a run of GC content 50%. Each is the mean
# over the runs of simulate.py, which has the GC contents and lengths of the runs.

context_lens = (3, 5, 7, 10, 15)
run_lens = sim.run_lens
flank = sim.flank
run_gcs = sim.run_gcs


# The entropy that chr_aln has for each base of each of seqs, in bits, as an array with a
# row for each sequence, with a context of up to context_len bases before it, from how
# many of each nucleotide these have. seqs has a row for each sequence, of the index of
# each of its nucleotides in alph
def get_base_entropies(seqs, context_len, alpha):
    num_seqs, length = seqs.shape
    counts_to = np.zeros((num_seqs, length + 1, len(pc.alph)))
    counts_to[:, 1:][np.arange(num_seqs)[:, None], np.arange(length)[None, :], seqs] = 1
    counts_to = np.cumsum(counts_to, axis=1)

    ends = np.arange(length)
    begins = np.maximum(ends - context_len, 0)
    counts = counts_to[:, ends] - counts_to[:, begins]
    probs = (alpha * pc.alph_prob + counts) / (alpha + (ends - begins))[None, :, None]
    return -np.log2((probs**2).sum(axis=2))


# The entropy per base that chr_aln has for random sequence with all four nucleotides as
# likely, in bits, once there are context_len bases before a base: the expected -log2 of
# the kernel of a context, over how many of each nucleotide it can have
def get_random_rate(context_len, alpha):
    def get_counts(total, parts):
        if parts == 1:
            yield (total,)
            return

        for first in range(total + 1):
            for rest in get_counts(total - first, parts - 1):
                yield (first,) + rest

    rate = 0.0
    for counts in get_counts(context_len, len(pc.alph)):
        prob = math.factorial(context_len) / math.prod(math.factorial(c) for c in counts) \
            * pc.alph_prob**context_len
        kernel = sum(((alpha * pc.alph_prob + c) / (alpha + context_len))**2 for c in counts)
        rate -= prob * math.log2(kernel)

    return rate


if __name__ == "__main__":
    alpha = pc.alpha
    runs = sim.load()["runs"]

    # [GC content][context][run] for the entropy in the run over that of random sequence
    in_run = np.zeros((len(run_gcs), len(context_lens), len(run_lens)))
    random_rates = [get_random_rate(context_len, alpha) for context_len in context_lens]
    for r, run_len in enumerate(run_lens):
        for kind, gc in enumerate(run_gcs):
            seqs = runs[gc, run_len]
            # the run is what the sequence has between its flanks
            run_end = seqs.shape[1] - flank
            for c, context_len in enumerate(context_lens):
                entropies = get_base_entropies(seqs, context_len, alpha)
                in_run[kind, c, r] = entropies[:, flank:run_end].mean(axis=1).mean() / random_rates[c]

    for kind, gc in enumerate(run_gcs):
        name = f"run of GC content {gc}%"
        print(f"{name}: entropy per base in the run, over that of random sequence (alpha = {alpha:g})")
        print("context\t" + "\t".join(f"run {n}" for n in run_lens))
        for c, context_len in enumerate(context_lens):
            print(f"{context_len}\t" + "\t".join(f"{v:.3f}" for v in in_run[kind, c]))
        print()

    # A panel for each GC content of the run: the entropy in the run over the length of the
    # run, with a line for each length of the context
    colors = ("#0072B2", "#56B4E9", "#009E73", "#E69F00", "#D55E00")
    fig, axes = plt.subplots(1, len(run_gcs), figsize=(15, 4.5))
    for ax, in_runs, gc in zip(axes, in_run, run_gcs):
        for c, context_len in enumerate(context_lens):
            ax.plot(run_lens, in_runs[c], "o-", color=colors[c], linewidth=2, markersize=4,
                    label=f"context of {context_len}")

        ax.set_title(f"run of GC content {gc}%")
        # a log scale with the usual ticks: 10 and 100, and the minor ones at each of their
        # multiples between them, which get closer together as they go
        ax.set_xscale("log")
        ax.xaxis.set_major_locator(ticker.LogLocator(base=10))
        ax.xaxis.set_major_formatter(ticker.FuncFormatter(lambda x, _: f"{x:g}"))
        ax.xaxis.set_minor_locator(ticker.LogLocator(base=10, subs=range(2, 10)))
        ax.xaxis.set_minor_formatter(ticker.NullFormatter())
        # from 1, so that the first decade is there in full
        ax.set_xlim(left=1)
        ax.tick_params(axis="x", which="major", length=7)
        ax.tick_params(axis="x", which="minor", length=4)
        ax.set_xlabel("length of the run (bases)")
        ax.set_ylim(0, 1.05)
        ax.grid(color="#e6e6e6", linewidth=0.8)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)

    axes[0].set_ylabel("entropy per base in the run,\nover that of random sequence")
    axes[0].legend(loc="lower left", frameon=False)
    fig.tight_layout()
    fig.savefig(__file__.replace(".py", ".pdf"))
    fig.savefig(__file__.replace(".py", ".svg"))
