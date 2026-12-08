import math
from fractions import Fraction

import matplotlib.pyplot as plt

# Arial, with the symbols that are written as $k$ in its italic
plt.rcParams.update({
    "font.family": "Arial",
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    # text in the PDF stays text, in Arial itself
    "pdf.fonttype": 42,
})

# exact: in floats, S_i = S_{i-1} - P_{i-1} has no correct digits left once S_i is near
# 1e-16, which is at about i = 400 for these, and E_i is off by 1% from i = 383
p = Fraction("0.005")
q = 1 - p
k = 31

def generate_est(n):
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


# The line that E_n gets to as n grows, as its slope and its value at n = 0
def get_limit():
    pf = float(p)
    qf = float(q)

    # what S_i falls by per base in the limit: the x in (0, 1) at which the weights
    # w_j = p q^(j-1) / x^j of a mismatch after j - 1 matches, j = 1..k, sum to 1
    def get_weights(x):
        return [pf * qf**(j-1) / x**j for j in range(1, k + 1)]

    lo, hi = 0.0, 1.0
    for _ in range(200):
        x = (lo + hi) / 2
        if sum(get_weights(x)) > 1:
            lo = x
        else:
            hi = x

    # one mismatch per mean number of bases from a mismatch to the next, with those
    # weights. This is that mean, inverted
    slope = (qf - x) / ((1 - x) * k - x)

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


if __name__ == "__main__":
    max_n = 200
    # pn, sn, en, vn = generate_est(max_n)
    pn, sn, en, vn = generate_est(max_n)

    fig, ax = plt.subplots(figsize=(8, 4.5))
    slope, at_zero = get_limit()
    ax.plot(range(max_n + 1), [float(e) for e in en], color="#257de0", linewidth=2,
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
    for lo, hi, color, label in ((wide_lower, wide_upper, "#e9f2fc", "5th to 95th percentile"),
                                 (near_lower, near_upper, "#c8def7", "within 1.5 IQR of the quartiles"),
                                 (lower, upper, "#9dc4f1", "25th to 75th percentile")):
        ax.fill_between(ns, lo, hi, color=color, linewidth=0, label=f"exact, {label}")
    ax.plot([k, max_n], [slope * k + at_zero, slope * max_n + at_zero], color="#191919", linewidth=1.2,
            linestyle="--", label=f"limit: {slope:.5f} $n$ {'+' if at_zero >= 0 else chr(0x2212)} {abs(at_zero):.4f}")

    # minigraph_c2 = 0.05 * math.exp(-0.02 * k)
    # ax.plot([0, max_n], [0, minigraph_c2 * max_n], color="#ec4647", linewidth=1.5, linestyle="--",
    #         label="minigraph")

    # kmers = [get_mutated_kmers(n) for n in range(max_n + 1)]
    # ax.plot(range(max_n + 1), [mean for mean, var in kmers], color="#00b894", linewidth=2,
    #         label="mutated $k$-mers of $n$ bases, mean \u00b1 1 sd (Blanca et al.)")
    # ax.fill_between(range(max_n + 1), [max(mean - math.sqrt(var), 0) for mean, var in kmers],
    #                 [mean + math.sqrt(var) for mean, var in kmers], color="#00b894", alpha=0.15, linewidth=0)
    # ax.legend(loc="upper left", bbox_to_anchor=(0.12, 1), frameon=False)

    # the bands are drawn widest first, and listed narrowest first
    handles, labels = ax.get_legend_handles_labels()
    order = [0, 3, 2, 1] + list(range(4, len(handles)))
    ax.legend([handles[i] for i in order], [labels[i] for i in order], loc="upper left",
              bbox_to_anchor=(0.12, 1), frameon=False)
    ax.axvline(k, color="#666666", linewidth=1, linestyle=":")
    ax.annotate(f"$n$ = $k$ = {k}", (k, 0.5), xycoords=("data", "axes fraction"), xytext=(4, 0),
                textcoords="offset points", va="center", color="#666666")
    ax.set_xlim(0, max_n)
    # room for the bands, and no more
    ax.set_ylim(0, max(near_upper + wide_upper) + 1)
    ax.set_xlabel("$n$ (bases up to the end of the first $k$-mer match)")
    ax.set_ylabel("expected number of mismatches")
    ax.set_title(f"Expected mismatches before the first $k$-mer match ($p$ = {float(p)}, $k$ = {k})")
    ax.grid(color="#e6e6e6", linewidth=0.8)
    # the grid over the bands, and under the lines
    ax.set_axisbelow("line")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(__file__.replace(".py", ".png"), dpi=150)
    fig.savefig(__file__.replace(".py", ".pdf"))
    plt.show()
