"""Pull and cache raw TAQ quotes, one parquet file per symbol-day.

The WRDS connection, the table-existence check and SQL quoting come from
replication/taq_queries.py (imported, not modified). The query differs from
taq_queries.cqm_quotes because cleaning needs more columns (quote condition,
cancel flag, security status) and a time window.

Column names are checked against information_schema before the query: required columns
must exist; missing optional columns are logged and skipped. `cross_stock.py schema` prints
the full column list so it can be verified against the TAQ documentation.
"""
from datetime import date
from pathlib import Path
from typing import List, Optional

import pandas as pd

from hrvar.config import cache_dir

STRING_COLS = ("sym_root", "sym_suffix", "ex", "qu_cond", "qu_cancel", "secstat_ind", "natl_bbo_luld",
               "luld_bbo_indicator", "natbbo_ind")


def table_name(day: date) -> tuple:
    return f"taqm_{day.year}", f"cqm_{day:%Y%m%d}"


def cqm_columns(day: date, db=None) -> pd.DataFrame:
    """Column names and types of taqm_YYYY.cqm_YYYYMMDD."""
    from replication.taq_queries import get_db
    db = db or get_db()
    schema, table = table_name(day)
    return db.raw_sql(f"""
        SELECT column_name, data_type FROM information_schema.columns
        WHERE table_schema = '{schema}' AND table_name = '{table}'
        ORDER BY ordinal_position""")


def raw_path(cfg, symbol: str, day: date) -> Path:
    p = cache_dir(cfg) / "raw"
    p.mkdir(parents=True, exist_ok=True)
    return p / f"{symbol}_{day:%Y%m%d}.parquet"


def pull_quotes(cfg, day: date, symbol: str, log=print, refresh: bool = False) -> pd.DataFrame:
    """One symbol-day of cqm quotes, from the cache if present.

    Times are integer microseconds after midnight: time_m_us (SIP), part_time_us (participant,
    may be missing). Rows keep TAQ order (time_m, qu_seqnum)."""
    path = raw_path(cfg, symbol, day)
    if path.exists() and not refresh:
        return pd.read_parquet(path)
    from replication.taq_queries import _sql_list, cqm_exists, get_db
    db = get_db()
    if not cqm_exists(day, db):
        raise FileNotFoundError(f"no cqm table for {day} on WRDS")
    cols = _select_columns(cfg, day, db, log)
    schema, table = table_name(day)
    tq = cfg["taq"]
    select = []
    for c in cols:
        if c in ("time_m", "part_time"):
            select.append(f"(EXTRACT(EPOCH FROM t.{c}) * 1000000)::bigint AS {c}_us")
        else:
            select.append(f"t.{c}")
    suffix = "AND (t.sym_suffix IS NULL OR t.sym_suffix = '')" if "sym_suffix" in cols else ""
    sql = f"""
        SELECT {', '.join(select)}
        FROM {schema}.{table} t
        WHERE t.sym_root IN ({_sql_list([symbol])})
              {suffix}
              AND t.time_m >= '{tq['pull_from']}' AND t.time_m <= '{tq['pull_to']}'
        ORDER BY t.time_m, t.qu_seqnum
    """
    df = db.raw_sql(sql)
    for c in ("bid", "bidsiz", "ask", "asksiz", "time_m_us", "part_time_us", "qu_seqnum", "part_time_nano"):
        if c in df:
            df[c] = pd.to_numeric(df[c], errors="coerce").astype("float64")
    for c in STRING_COLS:
        if c in df:
            df[c] = df[c].astype("string").fillna("").str.strip().astype("category")
    df.to_parquet(path, index=False)
    log(f"{day} {symbol}: pulled {len(df):,} cqm rows -> {path.name}")
    return df


def _select_columns(cfg, day, db, log) -> List[str]:
    have = set(cqm_columns(day, db)["column_name"])
    tq = cfg["taq"]
    missing = [c for c in tq["required_columns"] if c not in have]
    if missing:
        raise KeyError(f"cqm_{day:%Y%m%d} lacks required column(s) {missing}; "
                       f"check `cross_stock.py schema --date {day}` and config.yaml taq.required_columns")
    opt_missing = [c for c in tq["optional_columns"] if c not in have]
    if opt_missing:
        log(f"{day}: optional cqm column(s) not present, skipped: {opt_missing}")
    return list(tq["required_columns"]) + [c for c in tq["optional_columns"] if c in have]


def pull_day(cfg, day: date, symbols: Optional[List[str]] = None, log=print) -> dict:
    """{symbol: raw quotes} for the system and burst symbols."""
    symbols = symbols or all_symbols(cfg)
    return {s: pull_quotes(cfg, day, s, log) for s in symbols}


def all_symbols(cfg) -> List[str]:
    b = cfg["burst_symbols"]
    return list(dict.fromkeys(cfg["system_symbols"] + b["market"] + b["sector"]))
