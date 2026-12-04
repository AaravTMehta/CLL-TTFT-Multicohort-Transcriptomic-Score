"""Figure style shared by all pipeline steps. Uses matplotlib's bundled DejaVu Sans and strips PNG metadata
so figures are byte-identical across machines (system fonts differ between computers)."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

plt.rcParams.update({"font.family": "DejaVu Sans", "svg.hashsalt": "cllttft"})


def save(fig, path, dpi=200):
    fig.savefig(path, dpi=dpi, metadata={"Software": None})
    plt.close(fig)
