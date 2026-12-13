import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import pytest


def pytest_addoption(parser):
    parser.addoption("--live", action="store_true", help="run live API connectivity tests")


def pytest_collection_modifyitems(config, items):
    if not config.getoption("--live"):
        skip = pytest.mark.skip(reason="live API test: use --live")
        for it in items:
            if "live" in it.keywords:
                it.add_marker(skip)
