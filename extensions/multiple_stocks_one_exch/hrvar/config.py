"""config.yaml loading and the paths every stage writes to."""
import copy
import os
from datetime import date, datetime, time
from pathlib import Path
from typing import Any, Dict, Optional

from hrvar import EXT_DIR

DEFAULT_CONFIG = EXT_DIR / "config.yaml"
US_PER_S = 1_000_000


def load_config(path: Optional[Path] = None, overrides: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
    """Read config.yaml. `overrides` is a nested dict merged on top (used by sensitivity runs)."""
    import yaml
    path = Path(path) if path else DEFAULT_CONFIG
    with open(path, encoding="utf-8") as f:
        cfg = yaml.safe_load(f)
    if overrides:
        cfg = deep_merge(cfg, overrides)
    cfg["_path"] = str(path)
    return cfg


def deep_merge(base: Dict[str, Any], extra: Dict[str, Any]) -> Dict[str, Any]:
    out = copy.deepcopy(base)
    for k, v in extra.items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = deep_merge(out[k], v)
        else:
            out[k] = v
    return out


def to_date(x) -> date:
    if isinstance(x, datetime):
        return x.date()
    if isinstance(x, date):
        return x
    return date.fromisoformat(str(x))


def hms_to_us(s: str) -> int:
    """'09:45:00' (or '09:45') -> microseconds after midnight."""
    t = time.fromisoformat(s if s.count(":") == 2 else s + ":00")
    return ((t.hour * 60 + t.minute) * 60 + t.second) * US_PER_S + t.microsecond


def session_us(cfg) -> tuple:
    """(start, end, presample start) of the session in microseconds after midnight."""
    s = cfg["session"]
    start, end = hms_to_us(s["start"]), hms_to_us(s["end"])
    return start, end, start - int(s["presample_s"] * US_PER_S)


# ---------------------------------------------------------------- output paths
def out_root(cfg, out_dir: Optional[Path] = None) -> Path:
    """Where a job writes: $OUT_DIR in a WRDS batch job, else the extension folder."""
    if out_dir:
        return Path(out_dir)
    env = os.environ.get("OUT_DIR")
    return Path(env) if env else EXT_DIR


def results_dir(cfg, out_dir: Optional[Path] = None) -> Path:
    p = out_root(cfg, out_dir) / cfg["output"]["results_dir"]
    p.mkdir(parents=True, exist_ok=True)
    return p


def figures_dir(cfg) -> Path:
    p = EXT_DIR / cfg["output"]["figures_dir"]
    p.mkdir(parents=True, exist_ok=True)
    return p


def diagnostics_dir(cfg, out_dir: Optional[Path] = None) -> Path:
    p = results_dir(cfg, out_dir) / "diagnostics"
    p.mkdir(parents=True, exist_ok=True)
    return p


def cache_dir(cfg) -> Path:
    """Raw-TAQ and stage cache. On WRDS: <scratch>/<group>/<user>/crossstock_cache, so every
    day's jobs (calibration, then estimation) share one pull. Locally: <extension>/cache."""
    configured = cfg.get("taq", {}).get("cache_dir")
    if configured:
        p = Path(configured).expanduser()
    elif os.environ.get("CROSS_STOCK_CACHE"):
        p = Path(os.environ["CROSS_STOCK_CACHE"])
    elif os.environ.get("OUT_DIR"):
        # OUT_DIR = /scratch/<group>/<user>/<job name>/<job id>
        p = Path(os.environ["OUT_DIR"]).parent.parent / "crossstock_cache"
    else:
        p = EXT_DIR / "cache"
    p.mkdir(parents=True, exist_ok=True)
    return p


def latency_file(cfg) -> Path:
    """The frozen venue delays. Read from the extension's results folder (synced to WRDS)."""
    return EXT_DIR / cfg["output"]["results_dir"] / "latency.parquet"
