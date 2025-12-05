import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator


def fire_fig_template_ax(xvar="gmt"):
    fig, axs = plt.subplots(ncols=2, nrows=2, figsize=(10, 10))
    scens_neat = ["(a) SSP1-2.6", "(b) SSP5-3.4-OS", "(c) SSP2-4.5", "(d) SSP5-8.5"]
    if xvar == "gmt":
        for ax in axs.flatten():
            ax.set_xlim(0, 8)
            ax.set_ylim(-1, 1)
            ax.hlines(0, 0, 8, color="k", linestyle="-")
            ax.set_xlabel("GMT (℃)")
            ax.set_title(scens_neat.pop(0), loc="left")
            ax.set_yticks([-1, -0.5, 0, 0.5, 1])
    elif xvar == "year":
        for ax in axs.flatten():
            ax.set_xlim(1950, 2300)
            ax.set_ylim(0, 0.5)
            ax.hlines(0, 1950, 2300, color="k", linestyle="-")
            ax.set_xlabel("Year")
            ax.set_title(scens_neat.pop(0), loc="left")
            ax.set_yticks([0, 0.1, 0.2, 0.3, 0.4, 0.5])
    # plt.tight_layout()
    return fig, axs


def fig1_2by_ax(xvar="gmt"):
    fig, axs = plt.subplots(ncols=2, nrows=2, figsize=(8, 8))
    scens_neat = ["(a) SSP1-2.6", "(b) SSP5-3.4-OS", "(c) SSP2-4.5", "(d) SSP5-8.5"]
    if xvar == "gmt":
        for ax in axs.flatten():
            ax.set_xlim(0, 8)
            ax.set_ylim(-1, 1)
            ax.hlines(0, 0, 8, color="k", linestyle="-")

            ax.set_title(scens_neat.pop(0), loc="left")
            ax.set_yticks([-1, -0.5, 0, 0.5, 1])
            if ax == axs[0, 0]:
                ax.set_ylabel("NEP \n(Gt C yr$^{-1}$)", rotation="horizontal")
                ax.text(6, 0.1, "Sink", ha="left", va="bottom")
                ax.text(6, -0.1, "Source", ha="left", va="top")
                ax.arrow(
                    5.5,
                    0.1,
                    0,
                    0.5,
                    head_width=0.25,
                    head_length=0.1,
                    width=0.01,
                    fc="k",
                    ec="k",
                )
                ax.arrow(
                    5.5,
                    -0.1,
                    0,
                    -0.5,
                    head_width=0.25,
                    head_length=0.1,
                    width=0.01,
                    fc="k",
                    ec="k",
                )
            elif ax == axs[1, 0]:
                ax.set_ylabel("NEP (Gt C yr$^{-1}$)")
            if ax == axs[1, 0] or ax == axs[1, 1]:
                ax.set_xlabel("GMT (℃)")

    elif xvar == "year":
        for ax in axs.flatten():
            ax.set_xlim(1950, 2300)
            ax.set_ylim(-1, 1)
            ax.hlines(0, 1950, 2300, color="k", linestyle="-")
            # ax.set_xlabel("Year")
            if ax == axs[1, 0] or ax == axs[1, 1]:
                ax.set_xlabel("Year")
            ax.set_title(scens_neat.pop(0), loc="left")
            ax.set_yticks([-1, -0.5, 0, 0.5, 1])
            if ax == axs[0, 0]:
                ax.set_ylabel(
                    "NEP (Gt C yr$^{-1}$)",
                    #   rotation='horizontal',
                )

                ax.text(2225, 0.25, "Sink", ha="left", va="bottom", fontsize=9)
                ax.text(2225, -0.25, "Source", ha="left", va="top", fontsize=9)
                ax.arrow(
                    2200,
                    0.25,
                    0,
                    0.5,
                    head_width=10,
                    head_length=0.1,
                    width=0.01,
                    fc="k",
                    ec="k",
                )
                ax.arrow(
                    2200,
                    -0.25,
                    0,
                    -0.5,
                    head_width=10,
                    head_length=0.1,
                    width=0.01,
                    fc="k",
                    ec="k",
                )
            elif ax == axs[1, 0]:
                ax.set_ylabel("NEP (Gt C yr$^{-1}$)")
    # plt.tight_layout()
    return fig, axs


def fig_cum_2by_ax(xvar="gmt"):
    fig, axs = plt.subplots(ncols=2, nrows=2, figsize=(8, 8))
    scens_neat = ["(a) SSP1-2.6", "(b) SSP5-3.4-OS", "(c) SSP2-4.5", "(d) SSP5-8.5"]
    if xvar == "gmt":
        for ax in axs.flatten():
            ax.set_xlim(0, 8)
            ax.set_ylim(0, 100)
            ax.hlines(0, 0, 8, color="k", linestyle="-")

            ax.set_title(scens_neat.pop(0), loc="left")
            ax.set_yticks([-1, -0.5, 0, 0.5, 1])
            if ax == axs[1, 0]:
                ax.set_ylabel("NEP (Gt C yr$^{-1}$)")
            if ax == axs[1, 0] or ax == axs[1, 1]:
                ax.set_xlabel("GMT (℃)")

    elif xvar == "year":
        for ax in axs.flatten():
            ax.set_xlim(1950, 2300)
            ax.set_ylim(-100, 100)
            ax.hlines(0, 1950, 2300, color="k", linestyle="-")
            # ax.set_xlabel("Year")
            if ax == axs[1, 0] or ax == axs[1, 1]:
                ax.set_xlabel("Year")
            ax.set_title(scens_neat.pop(0), loc="left")
            ax.set_yticks([-100, -75, -50, -25, 0, 25, 50, 75, 100])
            if ax == axs[1, 0] or ax == axs[0, 0]:
                ax.set_ylabel("Cumulative NEP (Gt C)")
    # plt.tight_layout()
    return fig, axs
