import math
from fractions import Fraction

import matplotlib.pyplot as plt
import numpy as np

import simulate as sim

# Arial, with the symbols that are written as $k$ in its italic
plt.rcParams.update({
    "font.family": "Arial",
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    # text in the PDF stays text, in Arial itself
    "pdf.fonttype": 42,
    # large enough to read when the figure is scaled down to the width of a page
    "font.size": 14,
    "legend.fontsize": 12,
    "legend.title_fontsize": 12,
})

# exact: in floats, S_i = S_{i-1} - P_{i-1} has no correct digits left once S_i is near
# 1e-16, which is at about i = 400 for these, and E_i is off by 1% from i = 383
p = Fraction("0.005")
q = 1 - p
k = 31

def generate_est(n, p=p):
    q = 1 - p
    pn = [0]
    sn = [Fraction(1)]
    en = [0]
    e2n = [0]
    for i in range(1, n + 1):
        # S_i = S_{i-1} - P_{i-1}: no run of k matches in the first i - 1 bases, so the
        # first run ends at base i or later
        sn.append(sn[-1] - pn[-1])

        # P_i: the first run of k matches ends at base i
        if i < k:
            pn.append(0)
        elif i == k:
            pn.append(q ** k)
        else:
            pn.append(p * (q**k) * sn[i-k])

        # E_i: the expected number of mismatches in the first i bases, given that the
        # first run of k matches ends at base i. Base i - k is a mismatch, and the
        # i - k - 1 bases before it have no run: those are the first i - k - 2 with no
        # run and any base after them, less the ones whose first run ends at base
        # i - k - 1. S_{i-k-1} / S_{i-k} is how the first of these compares to all
        if i <= k:
            # all k bases match
            en.append(0)
        elif i == k + 1:
            # a mismatch, then the k matches
            en.append(1)
        else:
            en.append(1 + en[-1-k] + sn[-2-k]/sn[-1-k]*(en[-1]-q-en[-1-k]))
            assert(en[-1] >= 0)

        # E2_i: the expected square of that number, given the same. With x mismatches
        # before the last one, it is (1 + x)^2 = 1 + 2 x + x^2
        if i <= k:
            e2n.append(0)
        elif i == k + 1:
            e2n.append(1)
        else:
            e2n.append(en[-1] * 2 - 1 + e2n[-1-k] + sn[-2-k]/sn[-1-k]*(e2n[-1]+q-2*q*en[-2]-e2n[-1-k]))
            assert(e2n[-1] >= 0)

    # V_i = E2_i - E_i^2: the variance of the number of mismatches, given the same
    vn = [e2 - e * e for e, e2 in zip(en, e2n)]
    return pn,sn,en,vn


# The distribution of the number of mismatches in the first i bases, given that the
# first run of k matches ends at base i, for each i from k to n: dist[i][m] is the
# probability of m mismatches. Each mismatch ends a piece of 1..k bases, the pieces add
# up to the i - k bases before the run, and every way to cut those into m pieces has
# the same probability, p^m q^(i-m). Over all m these add up to P_i, which is all that
# pn can give here: it and sn are already summed over the number of mismatches. All
# terms are positive, so floats are fine
def generate_dist(n, pn):
    # ways[m][l]: the ways to cut l bases into m pieces of 1..k bases
    ways = [[0] * (n - k + 1) for _ in range(n - k + 1)]
    ways[0][0] = 1
    for m in range(1, n - k + 1):
        prefix = [0]
        for w in ways[m-1]:
            prefix.append(prefix[-1] + w)

        for l in range(m, n - k + 1):
            ways[m][l] = prefix[l] - prefix[max(l - k, 0)]

    dist = [None] * k
    for i in range(k, n + 1):
        # P_i / q^i, so that the weights need p^m q^(i-m) / q^i = (p / q)^m alone
        total = float(pn[i] / q**i)
        dist.append([ways[m][i-k] * float(p / q)**m / total for m in range(i - k + 1)])
        assert(abs(sum(dist[-1]) - 1) < 1e-9)

    return dist


# The least m at which the probability of up to m mismatches reaches level
def get_quantile(probs, level):
    total = 0
    for m, prob in enumerate(probs):
        total += prob
        if total >= level:
            return m

    return len(probs) - 1


# The line that E_n gets to as n grows, as its slope and its value at n = 0. These are
# exact as the rest is, in fractions, but for x, which is the root of a polynomial of
# degree k and no fraction: it is within 2^-limit_bits of that root
limit_bits = 128

def get_limit():
    # what S_i falls by per base in the limit: the x in (0, 1) at which the weights
    # w_j = p q^(j-1) / x^j of a mismatch after j - 1 matches, j = 1..k, sum to 1
    def get_weights(x):
        return [p * q**(j-1) / x**j for j in range(1, k + 1)]

    lo, hi = Fraction(0), Fraction(1)
    for _ in range(limit_bits):
        x = (lo + hi) / 2
        if sum(get_weights(x)) > 1:
            lo = x
        else:
            hi = x

    # one mismatch per mean number of bases from a mismatch to the next, with those
    # weights. This is that mean, inverted
    slope = (q - x) / ((1 - x) * k - x)

    # E_n - slope * (n - k) gets to E[j^2] / E[j]^2 - 1
    second = sum(j * j * w for j, w in enumerate(get_weights(x), 1))
    return slope, second * slope**2 - 1 - slope * k


# The number of mutated k-mers among those of n bases that are each mutated with
# probability p, as its mean and its variance (Blanca et al. 2022). A k-mer is mutated
# if any of its bases is
def get_mutated_kmers(n):
    pf = float(p)
    kept = (1 - pf) ** k
    mutated = 1 - kept
    num_kmers = max(n - k + 1, 0)

    # two k-mers that begin d < k bases apart are both mutated with probability
    # 2 mutated - 1 + kept (1 - p)^d (their Lemma 1), and from k apart they are independent
    var = num_kmers * mutated * kept
    for d in range(1, min(k, num_kmers)):
        var += 2 * (num_kmers - d) * (kept * (1 - pf)**d - kept**2)

    return num_kmers * mutated, var


# There is nothing before k, so the x axis is split: it jumps from 0, which is where
# zero_at is, to break_to, with a gap in it and two marks where it does
zero_at = 22
break_to = 30

def split_x_axis(axis, max_n):
    axis.set_xlim(zero_at, max_n)
    axis.set_xticks([zero_at, break_to] + list(range(50, max_n + 1, 25)),
                    ["0", str(break_to)] + [str(n) for n in range(50, max_n + 1, 25)])
    gap = ((zero_at + break_to) / 2 - 0.9, (zero_at + break_to) / 2 + 0.9)
    axis.plot(gap, [0, 0], transform=axis.get_xaxis_transform(), color="#ffffff", linewidth=3,
              solid_capstyle="butt", clip_on=False, zorder=10)
    for at in gap:
        axis.plot([at - 0.6, at + 0.6], [-0.018, 0.018], transform=axis.get_xaxis_transform(),
                  color="#000000", linewidth=1, clip_on=False, zorder=11)


if __name__ == "__main__":
    max_n = 200
    # pn, sn, en, vn = generate_est(max_n)
    pn, sn, en, vn = generate_est(max_n)

    # two figures: the expected mismatches and how many there can be, and the expected
    # mismatches next to what other tools have for these bases, which is far more, and
    # to simulated sequences
    fig, ax = plt.subplots(figsize=(7, 4.8))
    tools_fig, tools_ax = plt.subplots(figsize=(7, 4.8))
    slope, at_zero = get_limit()
    ax.plot(range(break_to, max_n + 1), [float(e) for e in en[break_to:]], color="#0072B2", linewidth=2,
            label="exact")
    # the distribution is not symmetric, so the bands are as in a box plot: the
    # quartiles, and what is within 1.5 times the interquartile range of them, of the
    # numbers of mismatches that there can be
    dist = generate_dist(max_n, pn)
    ns = range(k, max_n + 1)

    # a mismatch at least every k bases before the run, and at most all of them
    least = [-(-(n - k) // k) for n in ns]
    most = [n - k for n in ns]
    lower = [get_quantile(dist[n], 0.25) for n in ns]
    upper = [get_quantile(dist[n], 0.75) for n in ns]
    near_lower = [max(math.ceil(lo - 1.5 * (hi - lo)), l) for lo, hi, l in zip(lower, upper, least)]
    near_upper = [min(math.floor(hi + 1.5 * (hi - lo)), m) for lo, hi, m in zip(lower, upper, most)]
    # and the 5th to the 95th percentile, which has room where the quartiles are the same
    wide_lower = [get_quantile(dist[n], 0.05) for n in ns]
    wide_upper = [get_quantile(dist[n], 0.95) for n in ns]
    for lo, hi, color, label in ((wide_lower, wide_upper, "#e6f1f7", "5th to 95th percentile"),
                                 (near_lower, near_upper, "#bfdcec", "within 1.5 IQR of the quartiles"),
                                 (lower, upper, "#8cc0dc", "25th to 75th percentile")):
        ax.fill_between(ns, lo, hi, color=color, linewidth=0, label=f"exact, {label}")
    ax.plot([k, max_n], [float(slope * k + at_zero), float(slope * max_n + at_zero)], color="#000000",
            linewidth=1.2, linestyle="--",
            label=f"limit: {float(slope):.5f} $n$ {'+' if at_zero >= 0 else chr(0x2212)} {abs(float(at_zero)):.4f}")

    # minigraph_c2 = 0.05 * math.exp(-0.02 * k)
    # ax.plot([0, max_n], [0, minigraph_c2 * max_n], color="#ec4647", linewidth=1.5, linestyle="--",
    #         label=f"minigraph: 0.05 e^(-0.02 $k$)")

    # kmers = [get_mutated_kmers(n) for n in range(max_n + 1)]
    # ax.plot(range(max_n + 1), [mean for mean, var in kmers], color="#00b894", linewidth=2,
    #         label="mutated $k$-mers of $n$ bases, mean \u00b1 1 sd (Blanca et al.)")
    # ax.fill_between(range(max_n + 1), [max(mean - math.sqrt(var), 0) for mean, var in kmers],
    #                 [mean + math.sqrt(var) for mean, var in kmers], color="#00b894", alpha=0.15, linewidth=0)
    # ax.legend(loc="upper left", bbox_to_anchor=(0.12, 1), frameon=False)

    # Stretches from a simulated sequence that has substitutions at the rate p, for
    # the mismatches that there are in those of each length (simulate.py), which are
    # with the same p and k. A long stretch is rare, so the stretches that the sequence
    # has enough of are not as long as max_n
    assert (sim.stretch_p, sim.stretch_k, sim.stretch_max_n) == (float(p), k, max_n), \
        "simulate.py has its stretches with another p, k or max_n"
    min_stretches = 30
    sim_hist = sim.load()["stretch_hist"]
    counts = sim_hist.sum(axis=1)

    # the lengths that enough of the simulated stretches have. With k bases there is
    # no mismatch, which the logarithmic axis that these are on cannot have
    tool_ns = range(k + 1, max_n + 1)
    sim_ns = [n for n in tool_ns if counts[n] >= min_stretches]

    # the mean of the mismatches in the stretches of each length, and the interval
    # that 95% of the stretches are in, from the 2.5th percentile to the 97.5th. The
    # counts are skewed, so this is not symmetric about the mean
    bar_step = 8
    bar_ns = sim_ns[::bar_step]
    bar_means = np.array([sim_hist[n] @ np.arange(sim_hist.shape[1]) / counts[n] for n in bar_ns])
    bar_ends = np.array([[get_quantile(sim_hist[n] / counts[n], level) for level in (0.025, 0.975)]
                         for n in bar_ns])
    bar_errs = [np.maximum(bar_means - bar_ends[:, 0], 0), np.maximum(bar_ends[:, 1] - bar_means, 0)]

    # What each tool has for the n bases, as mismatches: what it takes off for them,
    # in what it takes off for one mismatch between two long runs of matches
    # - chr_aln has the expected mismatches at the score of a mismatch, so the exact line
    # - ChainX (Jain et al. 2022) has an edit for each base that is in no anchor, and a
    #   mismatch is one edit. On one diagonal this is max(g1, g2), and its anchor at
    #   the end is the whole of the k-mer match, so it has the upper bound
    # - minimap2 has the bases that are in anchors, and no penalty for the others
    #   unless chain_skip_scale is set. A mismatch takes its own base off, so the n
    #   bases have those in no anchor, which is also the upper bound
    # - nucmer (MUMmer4, mgaps) has the bases that are in matches, less what two
    #   matches overlap by and how far apart their diagonals are, and nothing for the
    #   bases between two on one diagonal. So it has what minimap2 has
    # - Shaw and Yu (2023) have 1 for each k-mer match, less the same per base whether
    #   it matches or not. A mismatch takes off the k matches that it is in, and the n
    #   bases have one match where n matching bases have n
    # These are with one anchor, at the end of the n bases
    # the means as dots with their bars, at one length in bar_step, with which they do
    # not run together
    tools_ax.errorbar(bar_ns, bar_means, yerr=bar_errs, fmt="o", color="#0072B2", markersize=5,
                      elinewidth=1.2, capsize=2.5, zorder=3,
                      label="simulation: mean number of substitutions (bars: 95% of stretches)")
    tools_ax.plot(tool_ns, [float(en[n]) for n in tool_ns], color="#000000", linewidth=1.2,
                  label="chr_aln: theory (shading: 95% of stretches)")
    # what the bars of the simulation are, from the distribution: the 2.5th to the
    # 97.5th percentile of the mismatches in the stretches of each length. This is
    # listed with the line, as one
    theory_band = tools_ax.fill_between(tool_ns, [get_quantile(dist[n], 0.025) for n in tool_ns],
                                        [get_quantile(dist[n], 0.975) for n in tool_ns],
                                        color="#000000", alpha=0.13, linewidth=0)
    tools_ax.plot(tool_ns, [(n - 1) / k for n in tool_ns], color="#CC79A7", linewidth=2.5,
                  label="Shaw and Yu: ($n$ \u2212 1) / $k$")
    # ChainX, minimap2 and nucmer have the n - k bases before the k-mer match, which is
    # the most that the shading under this line gets to
    tools_ax.plot(tool_ns, [n - k for n in tool_ns], color="#009E73", linewidth=2,
                  label="ChainX, minimap2, nucmer")
    # The mismatches that there can be between two anchors, shaded. The most are the
    # bases between them in the sequence that has fewer, g1 or g2, as the others are
    # in a gap, and here both have the n - k bases before the k-mer match. The fewest
    # are one every k bases, without which there is a k-mer match before
    tools_ax.fill_between(tool_ns, [-(-(n - k) // k) for n in tool_ns], [n - k for n in tool_ns],
                          color="#D55E00", alpha=0.14, linewidth=0,
                          label="Upper and Lower Bound")
    # a logarithmic axis, on which the few mismatches that there are show next to the
    # many that the tools have. The legend is to the right of the line at k and over
    # the lines, with its rows close enough for the last to be clear of them
    tools_ax.set_yscale("log")
    # tools_ax.set_xscale("log")
    tools_ax.set_ylim(0.7, 500)
    tools_ax.set_yticks([1, 10, 100], ["1", "10", "100"])
    # the dots with bars are listed last unless they are moved, and they are first.
    # The line of chr_aln, which is the first that is listed, is over its shading
    tool_handles, tool_labels = tools_ax.get_legend_handles_labels()
    tool_handles[0] = (theory_band, tool_handles[0])
    tools_ax.legend(tool_handles[-1:] + tool_handles[:-1], tool_labels[-1:] + tool_labels[:-1],
                    loc="upper left", bbox_to_anchor=(0.06, 1), frameon=False, labelspacing=0.15,
                    borderaxespad=0.2)
    tools_ax.axvline(k, color="#666666", linewidth=2, linestyle=":")
    split_x_axis(tools_ax, max_n)
    tools_ax.set_xlabel("$n$ (bases up to the end of the first $k$-mer match)")
    tools_ax.set_ylabel("predicted number of substitutions")
    tools_ax.grid(color="#e6e6e6", linewidth=0.8)
    tools_ax.set_axisbelow(True)
    tools_ax.spines[["top", "right"]].set_visible(False)

    # the bands are drawn widest first, and listed narrowest first
    handles, labels = ax.get_legend_handles_labels()
    order = [0, 3, 2, 1] + list(range(4, len(handles)))
    ax.legend([handles[i] for i in order], [labels[i] for i in order], loc="upper left",
              bbox_to_anchor=(0.12, 1), frameon=False)
    ax.axvline(k, color="#666666", linewidth=2, linestyle=":")
    ax.annotate(f"$n$ = $k$ = {k}", (k, 0.5), xycoords=("data", "axes fraction"), xytext=(4, 0),
                textcoords="offset points", va="center", color="#666666")
    split_x_axis(ax, max_n)
    # room for the bands, and no more
    ax.set_ylim(0, max(near_upper + wide_upper) + 1)
    ax.set_xlabel("$n$ (bases up to the end of the first $k$-mer match)")
    ax.set_ylabel("expected number of mismatches")
    ax.grid(color="#e6e6e6", linewidth=0.8)
    # the grid over the bands, and under the lines
    ax.set_axisbelow("line")
    ax.spines[["top", "right"]].set_visible(False)
    for figure, name in ((fig, ""), (tools_fig, "_tools")):
        figure.tight_layout()
        figure.savefig(__file__.replace(".py", name + ".pdf"))
        figure.savefig(__file__.replace(".py", name + ".svg"))
