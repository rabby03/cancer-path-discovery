import importlib.util
from pathlib import Path
spec = importlib.util.spec_from_file_location("live_api_check", Path(__file__).resolve().parent.parent / "scripts" / "live_api_check.py")
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
check = m.check
