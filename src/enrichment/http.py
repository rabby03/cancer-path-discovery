"""HTTP client with timeouts, exponential backoff, rate-limit handling and
per-API statistics. Failures are always recorded, never swallowed."""
from __future__ import annotations
import time
from collections import Counter
from dataclasses import dataclass, field
from typing import Any, Callable

import requests

RETRY_STATUS = {429, 500, 502, 503, 504}


@dataclass
class ApiStats:
    name: str
    requests: int = 0          # logical requests
    successes: int = 0
    failures: int = 0
    empty: int = 0
    retries: int = 0
    status_codes: Counter = field(default_factory=Counter)
    errors: list = field(default_factory=list)

    def to_dict(self) -> dict:
        return {"name": self.name, "requests": self.requests, "successes": self.successes,
                "failures": self.failures, "empty_responses": self.empty, "retries": self.retries,
                "status_codes": {str(k): v for k, v in self.status_codes.items()},
                "errors": self.errors[:50], "n_errors_total": len(self.errors)}


@dataclass
class Result:
    ok: bool
    data: Any = None
    status: int | None = None
    error: str | None = None
    attempts: int = 1


class ApiClient:
    def __init__(self, name: str, session=None, timeout: float = 30, max_retries: int = 4,
                 backoff: float = 1.0, sleep: Callable[[float], None] = time.sleep,
                 user_agent: str = "cancer_path_discovery/1.0"):
        self.session = session or requests.Session()
        self.timeout, self.max_retries, self.backoff, self.sleep = timeout, max_retries, backoff, sleep
        self.headers = {"User-Agent": user_agent}
        self.stats = ApiStats(name)

    def request_json(self, method: str, url: str, params=None, data=None, headers=None) -> Result:
        """Return Result. ok=False for any failure (incl. HTTP 4xx such as 404;
        callers decide whether a 404 means 'empty')."""
        self.stats.requests += 1
        hdrs = {**self.headers, **(headers or {})}
        last_err, last_status = "unknown", None
        for attempt in range(self.max_retries + 1):
            if attempt:
                self.stats.retries += 1
            wait = self.backoff * (2 ** attempt)
            try:
                resp = self.session.request(method, url, params=params, data=data,
                                            headers=hdrs, timeout=self.timeout)
            except (requests.Timeout, requests.ConnectionError) as e:
                last_err, last_status = f"{type(e).__name__}: {str(e)[:200]}", None
                self.stats.status_codes["exception"] += 1
            except requests.RequestException as e:
                last_err = f"{type(e).__name__}: {str(e)[:200]}"
                self.stats.status_codes["exception"] += 1
                break
            else:
                status = resp.status_code
                last_status = status
                self.stats.status_codes[status] += 1
                if status == 200:
                    try:
                        payload = resp.json()
                    except ValueError:
                        last_err = "invalid_json"
                    else:
                        self.stats.successes += 1
                        return Result(True, payload, status, None, attempt + 1)
                elif status in RETRY_STATUS:
                    last_err = f"http_{status}"
                    if status == 429:
                        try:
                            wait = min(float(resp.headers.get("Retry-After", wait)), 60)
                        except (TypeError, ValueError):
                            pass
                else:
                    last_err = f"http_{status}"
                    break  # non-retryable
            if attempt < self.max_retries:
                self.sleep(wait)
        self.stats.failures += 1
        self.stats.errors.append({"url": url, "params": _brief(params), "status": last_status, "error": last_err})
        return Result(False, None, last_status, last_err, attempt + 1)


def _brief(p):
    s = str(p)
    return s if len(s) <= 200 else s[:200] + "..."
