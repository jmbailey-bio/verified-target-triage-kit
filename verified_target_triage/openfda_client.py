"""Portable OpenFDA FAERS & Fisher Exact DDI Helper (Golden Science Kit).

100% portable: zero hardcoded user paths. Optionally accelerates via the
fleet's shared Bio-API cache when BIO_API_CACHE_DIR is set in the environment,
and falls back seamlessly to standalone urllib + local .cache/ for external
reproducibility on GitHub.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import time
import urllib.error
import urllib.request
from pathlib import Path
from typing import Any

USER_AGENT = "jmbailey-bio-open-science/1.0"


def fetch_openfda_json(
    url: str,
    cache_dir: Path | None = None,
    retries: int = 4,
    timeout: int = 30,
    min_sleep_s: float = 0.28,
) -> dict[str, Any]:
    """Fetch OpenFDA JSON with strict NOT_FOUND->0 vs real-error exception semantics."""
    # Optional fleet-wide shared cache acceleration if available via env/PYTHONPATH
    if os.environ.get("BIO_API_CACHE_DIR"):
        try:
            import bio_api_cache  # type: ignore

            return bio_api_cache.fetch_openfda_json(url, timeout=timeout, retries=retries)
        except ImportError:
            pass

    cfile: Path | None = None
    if cache_dir is not None:
        cache_dir.mkdir(parents=True, exist_ok=True)
        cfile = cache_dir / f"openfda_{hashlib.sha256(url.encode('utf-8')).hexdigest()[:24]}.json"
        if cfile.exists():
            return json.loads(cfile.read_text(encoding="utf-8"))

    last_err: Exception | None = None
    for attempt in range(retries + 1):
        if attempt > 0:
            time.sleep(min(2.0 ** attempt, 15.0))
        else:
            time.sleep(min_sleep_s)
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                payload = json.loads(resp.read().decode("utf-8"))
                if not isinstance(payload, dict):
                    raise RuntimeError(f"Non-object JSON from OpenFDA: {url}")
                if "error" in payload:
                    raise RuntimeError(f"OpenFDA API error: {payload['error']}")
                if "count=" not in url and "meta" not in payload:
                    raise RuntimeError(f"OpenFDA payload missing meta block: {url}")
                if cfile is not None:
                    cfile.write_text(json.dumps(payload), encoding="utf-8")
                return payload
        except urllib.error.HTTPError as exc:
            raw = exc.read().decode("utf-8", errors="replace") if exc.fp else ""
            if exc.code == 404:
                try:
                    parsed = json.loads(raw)
                    err = parsed.get("error", {}) if isinstance(parsed, dict) else {}
                    code = str(err.get("code", "")).upper()
                    msg = str(err.get("message", ""))
                    if code == "NOT_FOUND" and "no matches found" in msg.lower():
                        empty = {"meta": {"results": {"total": 0}}, "results": [], "_openfda_not_found": True}
                        if cfile is not None:
                            cfile.write_text(json.dumps(empty), encoding="utf-8")
                        return empty
                    raise RuntimeError(f"OpenFDA HTTP 404 ({code}): {msg}") from exc
                except RuntimeError:
                    raise
                except Exception as parse_exc:
                    raise RuntimeError(f"OpenFDA HTTP 404 unparseable body: {raw[:200]}") from parse_exc
            if exc.code in {429, 500, 502, 503, 504} and attempt < retries:
                last_err = exc
                continue
            raise RuntimeError(f"OpenFDA HTTP {exc.code}: {raw[:200]}") from exc
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            if attempt < retries:
                last_err = exc
                continue
            raise RuntimeError(f"OpenFDA network failure after {retries + 1} tries: {exc}") from exc

    raise RuntimeError(f"OpenFDA exhausted retries for {url}: {last_err}")


def haldane_or_ci95(a: int, b: int, c: int, d: int) -> tuple[float, float, float]:
    """Compute Odds Ratio and Woolf 95% CI with Haldane-Anscombe 0.5 continuity correction when needed."""
    aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    if 0.0 in (aa, bb, cc, dd):
        aa += 0.5
        bb += 0.5
        cc += 0.5
        dd += 0.5
    odds_ratio = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    lo = math.exp(math.log(odds_ratio) - 1.959963984540054 * se)
    hi = math.exp(math.log(odds_ratio) + 1.959963984540054 * se)
    return odds_ratio, lo, hi
