"""Figure style shared by all pipeline steps. Figures must be byte-identical on any machine, so this module
(1) resets matplotlib to its built-in defaults, ignoring any local matplotlibrc (one changed text hinting),
(2) uses matplotlib's bundled DejaVu Sans instead of system fonts, and (3) strips PNG metadata."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

plt.rcdefaults()
plt.rcParams.update({"font.family": "DejaVu Sans", "text.hinting": "default", "figure.dpi": 100, "svg.hashsalt": "cllttft"})


def save(fig, path, dpi=200):
    fig.savefig(path, dpi=dpi, metadata={"Software": None})
    plt.close(fig)
