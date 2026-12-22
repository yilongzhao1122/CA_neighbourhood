from layout import *


def draw(c):
    t = tab("c_" + VIEW)
    c.title("Environmental MAGs by habitat")
    a = c.box(20.4, 9.8, 46.4, 31.6)
    a.barh(np.arange(len(t)), t.genomes, height=0.635, color=t.colour, edgecolor="none")
    a.set_yticks(np.arange(len(t)), t.group)
    a.set(xlim=(0, 80000), ylim=(len(t) - 0.56, -0.56))
    a.set_xticks(
        [0, 20000, 40000, 60000, 80000], ["0", "20,000", "40,000", "60,000", "80,000"]
    )
    a.spines["left"].set_visible(False)
    a.tick_params(axis="y", length=0, pad=3.5)
    for j, n in enumerate(t.genomes):
        a.annotate(
            f"{n:,}",
            (n, j),
            xytext=(3, 0),
            textcoords="offset points",
            ha="left",
            va="center",
            fontsize=6.6,
        )
    a.set_xlabel("Number of MAGs")


if __name__ == "__main__":
    single("c", draw)
