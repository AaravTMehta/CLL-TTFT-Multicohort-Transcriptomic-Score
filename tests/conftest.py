"""Make the tests use this checkout's package (src/), never another installed copy, so they always check this
repository's README and results."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
for m in [m for m in sys.modules if m == "cllttft" or m.startswith("cllttft.")]:
    del sys.modules[m]


def pytest_sessionstart(session):
    from cllttft.paths import REPO
    assert Path(REPO).resolve() == ROOT, f"tests would check {REPO}, not this checkout {ROOT}"
