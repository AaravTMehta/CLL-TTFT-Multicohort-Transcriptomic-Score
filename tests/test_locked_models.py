"""Locked model files must never change (no patient data needed)."""
import hashlib
import pytest
from cllttft.paths import MODELS
from cllttft.models import model1, model2, model3, model4


@pytest.mark.parametrize("folder", ["model1_locked", "model2_locked", "model3_locked", "model4_locked"])
def test_sha256sums(folder):
    d = MODELS / folder
    for line in (d / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split()
        assert hashlib.sha256((d / name).read_bytes()).hexdigest() == digest, f"{folder}/{name} changed"


def test_model_shapes():
    assert len(model1()) == 30 and len(model2()) == 50 and len(model3()) == 200 and len(model4()) == 1000
