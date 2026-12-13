import pytest


@pytest.mark.live
def test_live_api_connectivity():
    """Run with: pytest --live tests/test_live_apis.py  (requires internet)."""
    from scripts_live import check
    r = check()
    assert all(v[0] == "success" for v in r.values()), r
