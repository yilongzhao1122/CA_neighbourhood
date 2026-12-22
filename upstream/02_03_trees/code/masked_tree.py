"""Rebuild the masked tree component for Supplementary Fig. 5a."""

from plotlib import plt, radial, out


def main():
    fig = plt.figure(figsize=(91.5 / 25.4, 96 / 25.4))
    a = fig.add_axes([2 / 91.5, 2 / 96, 87.5 / 91.5, 92 / 96])
    a.set(xlim=(0, 87.5), ylim=(92, 0))
    a.axis("off")
    radial(a, "mask", True)
    fig.savefig(out / "Masked_tree.pdf")
    plt.close(fig)


if __name__ == "__main__":
    main()
