import math

import matplotlib.pyplot as plt
import numpy as np

import plot_alpha as pa
import plot_complexity as pc
import score_models as sm
import simulate as sim

# The alpha with which what chr_aln has over the GC content is the closest to what Kmask
# has with its l, on the scale of the right of plot_alpha.py: over what each has at the
# highest GC content. The random sequences of chr_aln are the same as those of
# plot_alpha.py, so its values are too. How close they are is the root mean square of how
# far apart they are, over the GC contents.
#
# chr_aln has its entropy per base exactly, but Kmask has the mean of the random
# sequences of simulate.py, so the confidence intervals are from resampling those, num_resamples times:
# of how far apart they are at each alpha, and of the alpha where they are the closest,
# which is found on fine_alphas for each resample.
#
# On the left, how far apart they are over alpha. On the right, the two over the GC
# content, with chr_aln at the alpha where they are the closest, and longdust on the same
# scale, which is not in the fit.

grid_alphas = np.logspace(-2, 1, 301)
fine_alphas = np.logspace(-2, 1, 3001)
num_steps = 60
num_resamples = 1000


if __name__ == "__main__":
    # Kmask with its l, and longdust, from the same sequences, and chr_aln from its own
    simulations = sim.load()
    kmask_means = simulations["kmask"]
    longdust_means = simulations["longdust"]
    hists = simulations["count_hists"]

    # each tool over its mean at the highest GC content, and the middle 95% of its
    # sequences on the same scale

    def get_tool_scaled(means):
        means = np.asarray(means)
        top = means[-1].mean()
        return means.mean(axis=1) / top, np.percentile(means, [2.5, 97.5], axis=1) / top

    kmask_rates, (kmask_lows, kmask_highs) = get_tool_scaled(kmask_means)
    longdust_rates, (longdust_lows, longdust_highs) = get_tool_scaled(longdust_means)

    # chr_aln, as plot_alpha.py has it: for each alpha, the exact entropy per base at each
    # GC content, over that at the highest, and the middle 95% of the random sequences
    # on the same scale
    count_probs = np.array([pa.get_count_probs(gc) for gc in pa.gcs])

    def get_rates(alphas):
        rates = count_probs @ pa.get_count_entropies(alphas)
        return rates / rates[-1]

    def get_scaled(alphas):
        count_entropies = pa.get_count_entropies(alphas)
        rates = count_probs @ count_entropies
        means = hists @ count_entropies / pa.seq_len
        return rates / rates[-1], np.percentile(means, [2.5, 97.5], axis=1) / rates[-1]

    def get_errors(rates, targets=kmask_rates):
        return np.sqrt(((rates - targets[:, None])**2).mean(axis=0))

    # The alpha on the grid where they are the closest, then between the alphas of the
    # grid on either side of it, a golden section search on a log scale, num_steps times
    grid_rates = get_rates(grid_alphas)
    grid_errors = get_errors(grid_rates)
    best = np.argmin(grid_errors)
    assert 0 < best < len(grid_alphas) - 1, "the closest alpha is at an end of the grid"
    low, high = math.log(grid_alphas[best - 1]), math.log(grid_alphas[best + 1])
    ratio = (math.sqrt(5) - 1) / 2
    for _ in range(num_steps):
        left, right = high - ratio * (high - low), low + ratio * (high - low)
        left_error, right_error = get_errors(get_rates([math.exp(left), math.exp(right)]))
        if left_error < right_error:
            high = right
        else:
            low = left
    alpha = math.exp((low + high) / 2)
    rates, (lows, highs) = get_scaled([alpha])
    error = get_errors(rates)[0]
    rates, lows, highs = rates[:, 0], lows[:, 0], highs[:, 0]

    # The resamples: the sequences of Kmask, drawn again with replacement at each GC
    # content, and what it has over them on the same scale
    resample_rng = np.random.default_rng(1)
    fine_rates = get_rates(fine_alphas)
    resampled_errors = []
    resampled_alphas = []
    for _ in range(num_resamples):
        picks = resample_rng.integers(0, kmask_means.shape[1], size=kmask_means.shape)
        resampled = np.take_along_axis(kmask_means, picks, axis=1).mean(axis=1)
        targets = resampled / resampled[-1]
        resampled_errors.append(get_errors(fine_rates, targets))
        resampled_alphas.append(fine_alphas[np.argmin(resampled_errors[-1])])
    fine_errors = get_errors(fine_rates)
    error_lows, error_highs = np.percentile(resampled_errors, [2.5, 97.5], axis=0)
    alpha_low, alpha_high = np.percentile(resampled_alphas, [2.5, 97.5])

    # The score model with the alpha as it is written in helpers_seq_enc.h, to the digits
    # that the legend has, which score_models.py has if helpers_seq_enc.h has this alpha
    written_alpha = float(f"{alpha:.3g}")
    model = sm.get_score_model(written_alpha)
    print(f"alpha {alpha:.4f} (95% CI {alpha_low:.4f} to {alpha_high:.4f}): root mean square difference "
          f"{error:.4f}, mk {float(model['mk']):.3f}, M {model['match_s']}, X {model['mismatch_s']}")
    if written_alpha != sm.get_chr_aln_alpha():
        print(f"helpers_seq_enc.h has alpha {sm.get_chr_aln_alpha():g}, not {written_alpha:g}")
    print("GC\tchr_aln\tKmask\tlongdust")
    for gc, rate, kmask_rate, longdust_rate in zip(pa.gcs, rates, kmask_rates, longdust_rates):
        print(f"{gc}%\t{rate:.3f}\t{kmask_rate:.3f}\t{longdust_rate:.3f}")

    chr_aln_color = "#0072B2"
    kmask_color = "#009E73"
    kmask_label = f"Kmask: $l$ = {pc.kmask_l}, $k$ = {pc.kmask_k}"
    longdust_color = "#D55E00"
    fig, (alpha_ax, gc_ax) = plt.subplots(1, 2, figsize=(14, 4.8))

    # how far apart they are over alpha
    # The intervals are too narrow to see over all of alpha, so they are also in an inset
    # that is zoomed in on the closest alpha. Each line is listed with its interval, as one
    def draw_errors(axis):
        band = axis.fill_between(fine_alphas, error_lows, error_highs, color="#000000", alpha=0.2, linewidth=0)
        line, = axis.plot(fine_alphas, fine_errors, color="#000000", linewidth=2)
        alpha_band = axis.axvspan(alpha_low, alpha_high, color="#0072B2", alpha=0.25, linewidth=0)
        alpha_line = axis.axvline(alpha, color="#0072B2", linewidth=1)
        return (band, line), (alpha_band, alpha_line)

    error_handle, alpha_handle = draw_errors(alpha_ax)
    alpha_ax.set_xscale("log")
    alpha_ax.set_xlim(fine_alphas[0], fine_alphas[-1])
    alpha_ax.set_xlabel("$\\alpha$")
    # with room over the curve for the legend and the inset
    alpha_ax.set_ylim(0, fine_errors.max() * 1.5)
    alpha_ax.set_ylabel(f"root mean square of\nchr_aln $-$ Kmask ($l$ = {pc.kmask_l})")
    alpha_ax.legend([error_handle, alpha_handle],
                    ["root mean square", f"$\\alpha$ = {alpha:.3g} ({alpha_low:.3g} to {alpha_high:.3g})"],
                    loc="upper left", frameon=False,
                    title=f"shading: 95% CI from {num_resamples} resamples of the Kmask sequences")

    # the inset: from 15% under the closest alpha to 15% over, and the errors there
    inset_ax = alpha_ax.inset_axes([0.12, 0.42, 0.42, 0.32])
    draw_errors(inset_ax)
    inset_ax.set_xscale("log")
    inset_x = (alpha / 1.15, alpha * 1.15)
    inset_ax.set_xlim(*inset_x)
    shown = (fine_alphas >= inset_x[0]) & (fine_alphas <= inset_x[1])
    inset_y = (error_lows[shown].min(), error_highs[shown].max())
    inset_margin = (inset_y[1] - inset_y[0]) * 0.05
    inset_ax.set_ylim(inset_y[0] - inset_margin, inset_y[1] + inset_margin)
    inset_ax.xaxis.set_minor_formatter(plt.FormatStrFormatter("%.2g"))
    inset_ax.xaxis.set_major_formatter(plt.FormatStrFormatter("%.2g"))
    inset_ax.yaxis.set_major_locator(plt.MaxNLocator(4))
    inset_ax.yaxis.set_major_formatter(plt.FormatStrFormatter("%.4f"))
    inset_ax.tick_params(labelsize=11, which="both")
    alpha_ax.indicate_inset_zoom(inset_ax, edgecolor="#666666")

    # the two over the GC content
    gc_ax.fill_between(pa.gcs, lows, highs, color=chr_aln_color, alpha=0.3, linewidth=0)
    gc_ax.plot(pa.gcs, rates, color=chr_aln_color, linewidth=2,
               label=f"chr_aln: $\\alpha$ = {alpha:.3g}, $\\bar M_k$ = {float(model['mk']):.2f}, "
                     f"$X$ = {model['mismatch_s']}")
    gc_ax.fill_between(pa.gcs, kmask_lows, kmask_highs, color=kmask_color, alpha=0.3, linewidth=0)
    gc_ax.plot(pa.gcs, kmask_rates, color=kmask_color, linewidth=2, label=kmask_label)
    gc_ax.fill_between(pa.gcs, longdust_lows, longdust_highs, color=longdust_color, alpha=0.3, linewidth=0)
    gc_ax.plot(pa.gcs, longdust_rates, color=longdust_color, linewidth=2,
               label=f"longdust: entropy of the {pc.longdust_k}-mer counts (not fitted)")
    gc_ax.set_xticks(pa.gcs[::2], [f"{gc}%" for gc in pa.gcs[::2]])
    gc_ax.set_xlim(pa.gcs[0], pa.gcs[-1])
    gc_ax.set_xlabel("GC content")
    gc_ax.set_ylabel(f"entropy per base,\nover that at GC content {pa.gcs[-1]}%")
    # from 0.5, as in plot_alpha.py, or from under the least shading, to a tenth, and up
    # to over the most shading
    gc_ax.set_ylim(min(0.5, math.floor(min(lows.min(), kmask_lows.min(), longdust_lows.min()) * 10) / 10),
                   max(highs.max(), kmask_highs.max(), longdust_highs.max()) + 0.01)
    gc_ax.legend(loc="lower right", frameon=False,
                 title=f"shading: 95% of means over {pa.seq_len} bases ($M$ = {model['match_s']})")

    for ax in (alpha_ax, gc_ax):
        ax.grid(color="#e6e6e6", linewidth=0.8)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)

    fig.tight_layout()
    fig.savefig(__file__.replace(".py", ".pdf"))
    fig.savefig(__file__.replace(".py", ".svg"))
