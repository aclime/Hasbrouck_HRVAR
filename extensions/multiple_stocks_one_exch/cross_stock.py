#!/usr/bin/env python3
"""
Cross-stock information shares at 10 µs (AAPL, NVDA, SPY on NASDAQ): command line.

Run from the repo root. The usual sequence (see README.md):

    python extensions/multiple_stocks_one_exch/cross_stock.py test                 # tests 1-4 (required first)
    python extensions/multiple_stocks_one_exch/cross_stock.py setup                # WRDS checks, once
    python extensions/multiple_stocks_one_exch/cross_stock.py days                 # the 10 trading days
    python extensions/multiple_stocks_one_exch/cross_stock.py schema --date 2026-09-17   # verify cqm columns
    python extensions/multiple_stocks_one_exch/cross_stock.py submit calibrate     # one job per day
    python extensions/multiple_stocks_one_exch/cross_stock.py fetch-all calibrate
    python extensions/multiple_stocks_one_exch/cross_stock.py pool-latency         # -> results/latency.parquet
    python extensions/multiple_stocks_one_exch/cross_stock.py submit run-day --dates 2026-09-17 -- --resolution-us 100 --tag proto100
    python extensions/multiple_stocks_one_exch/cross_stock.py submit run-day       # all days at 10 µs
    python extensions/multiple_stocks_one_exch/cross_stock.py fetch-all run-day
    python extensions/multiple_stocks_one_exch/cross_stock.py aggregate            # tables, figures, REPORT.md

Job commands (what a batch job runs; also usable directly where ~/.pgpass reaches WRDS):
    calibrate --date D ...     latency calibration and halt screen for day(s)
    run-day   --date D ...     the estimation for day(s)
"""
import argparse
import subprocess
import sys
from datetime import date
from pathlib import Path

EXT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(EXT_DIR))
sys.path.insert(0, str(EXT_DIR.parent.parent))

import hrvar  # noqa: E402,F401
from hrvar.config import load_config  # noqa: E402


def _days(cfg, dates):
    if dates:
        return dates
    from hrvar.aggregate import write_days
    t = write_days(cfg)
    return [d for d in t.loc[t["status"] == "used", "date"]]


def cmd_test(a):
    sys.exit(subprocess.call([sys.executable, "-m", "pytest", str(EXT_DIR / "tests"), "-q", *a.pytest_args]))


def cmd_days(a):
    from hrvar.aggregate import write_days
    from hrvar.calendar import NeedUserInput
    try:
        write_days(load_config(a.config))
    except NeedUserInput as e:
        sys.exit(f"ASK: {e}")


def cmd_schema(a):
    from hrvar.io_taq import cqm_columns
    print(cqm_columns(a.date).to_string(index=False))


def cmd_venues(a):
    """Venue codes and quote counts per symbol (to verify nasdaq_codes / exclude_venue_codes)."""
    from hrvar.io_taq import all_symbols, pull_quotes
    from hrvar.venues import venue_name
    cfg = load_config(a.config)
    nasdaq, excl = set(map(str, cfg["nasdaq_codes"])), set(map(str, cfg["exclude_venue_codes"]))
    for s in all_symbols(cfg):
        q = pull_quotes(cfg, a.date, s)
        print(f"\n{s}: {len(q):,} quotes")
        for code, n in q["ex"].astype(str).value_counts().items():
            role = "NASDAQ" if code in nasdaq else ("excluded" if code in excl else "rest of market")
            print(f"  {code:3s} {venue_name(cfg, code):16s} {n:>10,}  {role}")


def cmd_taq_check(a):
    """Everything still to confirm about the cqm columns, for one date."""
    import numpy as np
    from hrvar.clean import condition_name, kept_conditions, quote_plan
    from hrvar.io_taq import all_symbols, cqm_columns, pull_quotes
    cfg = load_config(a.config)
    wanted = cfg["taq"]["required_columns"] + cfg["taq"]["optional_columns"]
    try:
        cols = cqm_columns(a.date)
        print("Columns used (name, type; 'MISSING' if absent):")
        have = dict(zip(cols["column_name"], cols["data_type"]))
        for c in wanted:
            print(f"  {c:20s} {have.get(c, 'MISSING')}")
        print("\nOther columns in the table:", ", ".join(c for c in cols["column_name"] if c not in wanted))
    except Exception as e:      # no WRDS connection: the value checks below still run on cached pulls
        print(f"(schema unavailable: {type(e).__name__}: {e})")
    for s in all_symbols(cfg):
        q = pull_quotes(cfg, a.date, s)
        plan = quote_plan(cfg, s)
        print(f"\n=== {s} ({plan}): {len(q):,} quotes")
        if "qu_cond" in q:
            keep = kept_conditions(cfg, s)
            for code, n in q["qu_cond"].astype(str).str.strip().value_counts().items():
                print(f"  qu_cond {code or '(blank)':8s} {n:>10,}  {condition_name(cfg, plan, code):45s} "
                      f"{'kept' if code in keep else 'dropped'}")
        for c in ("qu_cancel", "secstat_ind", "luld_bbo_indicator", "natl_bbo_luld", "natbbo_ind", "sym_suffix"):
            if c in q:
                vc = q[c].astype(str).str.strip().replace("", "(blank)").value_counts()
                print(f"  {c}: " + ", ".join(f"{k}={v:,}" for k, v in vc.items()))
        if "part_time_nano" in q:
            nn = q["part_time_nano"].dropna()
            print(f"  part_time_nano: min {nn.min():.0f}, max {nn.max():.0f} (expect 0-999), "
                  f"nonzero share {(nn != 0).mean():.3f}")
        t = q["part_time_us"].dropna().to_numpy(np.int64)
        if len(t):
            print(f"  part_time: {q['part_time_us'].isna().mean():.4%} missing; share of times that are whole "
                  f"10 µs = {np.mean(t % 10 == 0):.3f} (about 0.1 means real 1 µs precision); "
                  f"whole ms = {np.mean(t % 1000 == 0):.3f}")


def cmd_pull(a):
    from hrvar.io_taq import pull_day
    cfg = load_config(a.config)
    for d in a.date:
        pull_day(cfg, d)


def cmd_calibrate(a):
    import traceback
    from hrvar.run_day import calibrate
    cfg = load_config(a.config)
    failed = []
    for d in a.date:
        try:
            calibrate(cfg, d, a.output_dir)
        except Exception:
            print(f"FAILED {d}:\n{traceback.format_exc()}", flush=True)
            failed.append(d)
    sys.exit(1 if failed else 0)


def cmd_pool_latency(a):
    from hrvar.aggregate import pool_latency
    pool_latency(load_config(a.config))


def cmd_run_day(a):
    from hrvar.run_day import cmd_run_day as run
    sys.exit(run(a))


def cmd_aggregate(a):
    from hrvar.aggregate import aggregate
    aggregate(load_config(a.config), a.tag)


def cmd_submit(a):
    from hrvar.batch import job_for
    cfg = load_config(a.config)
    args = a.job_args[1:] if a.job_args[:1] == ["--"] else a.job_args
    job_for(a.stage, cfg).submit_days(_days(cfg, a.dates), args)


def cmd_fetch_all(a):
    from hrvar.batch import job_for
    job = job_for(a.stage, load_config(a.config))
    have = {p.name for p in Path(job.local_output_dir).iterdir()} if Path(job.local_output_dir).exists() else set()
    for row in job.submitted():
        if row["job_id"] in have and not a.refetch:
            continue
        try:
            job.fetch(row["job_id"], force=a.force)
        except SystemExit as e:
            print(f"{row['date']} job {row['job_id']}: {e}")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--config", type=Path, default=None, help="config.yaml (default: the one next to this script)")
    sub = p.add_subparsers(dest="command", required=True)

    sub.add_parser("test", help="run tests 1-4 (pytest); everything after `test` goes to pytest") \
        .set_defaults(func=cmd_test)
    sub.add_parser("days", help="select the trading days -> results/days_used.csv").set_defaults(func=cmd_days)
    s = sub.add_parser("schema", help="print the cqm table's columns for a date (verify names)")
    s.add_argument("--date", type=date.fromisoformat, required=True)
    s.set_defaults(func=cmd_schema)
    s = sub.add_parser("venues", help="venue codes and counts per symbol for a date (verify codes)")
    s.add_argument("--date", type=date.fromisoformat, required=True)
    s.set_defaults(func=cmd_venues)
    s = sub.add_parser("taq-check", help="column types, condition/cancel/halt values and timestamp precision for a date")
    s.add_argument("--date", type=date.fromisoformat, required=True)
    s.set_defaults(func=cmd_taq_check)
    s = sub.add_parser("pull", help="pull and cache raw quotes for date(s)")
    s.add_argument("--date", type=date.fromisoformat, nargs="+", required=True)
    s.set_defaults(func=cmd_pull)
    s = sub.add_parser("calibrate", help="latency calibration and halt screen for date(s) (job command)")
    s.add_argument("--date", type=date.fromisoformat, nargs="+", required=True)
    s.add_argument("--output-dir", type=Path, default=None)
    s.set_defaults(func=cmd_calibrate)
    sub.add_parser("pool-latency", help="pool calibrations -> results/latency.parquet").set_defaults(func=cmd_pool_latency)
    s = sub.add_parser("run-day", help="estimate day(s) (job command)")
    from hrvar.run_day import add_run_day_args
    add_run_day_args(s)
    s.set_defaults(func=cmd_run_day)
    s = sub.add_parser("aggregate", help="is_daily.parquet, summary, figures, REPORT.md")
    s.add_argument("--tag", default="main")
    s.set_defaults(func=cmd_aggregate)

    # WRDS batch commands (replication/wrds_batch.py underneath)
    s = sub.add_parser("submit", help="one WRDS job per day: submit calibrate|run-day [--dates ...] [-- args]")
    s.add_argument("stage", choices=["calibrate", "run-day"])
    s.add_argument("--dates", type=date.fromisoformat, nargs="+", default=None,
                   help="default: the usable days from `days`")
    s.add_argument("job_args", nargs=argparse.REMAINDER, help="arguments for the stage, after '--'")
    s.set_defaults(func=cmd_submit)
    s = sub.add_parser("fetch-all", help="fetch every submitted job of a stage not yet fetched")
    s.add_argument("stage", choices=["calibrate", "run-day"])
    s.add_argument("--force", action="store_true", help="fetch jobs without _SUCCESS too")
    s.add_argument("--refetch", action="store_true")
    s.set_defaults(func=cmd_fetch_all)
    for name, fn in (("setup", "setup"), ("status", "status"), ("disconnect", "disconnect")):
        s = sub.add_parser(name, help=f"WRDS {name}")
        s.set_defaults(func=lambda a, fn=fn: getattr(__import__("hrvar.batch", fromlist=["job_for"])
                                                    .job_for("run-day", load_config(a.config)), fn)())
    s = sub.add_parser("logs", help="print a job's log")
    s.add_argument("stage", choices=["calibrate", "run-day"])
    s.add_argument("job_id")
    s.set_defaults(func=lambda a: __import__("hrvar.batch", fromlist=["job_for"]).job_for(a.stage, load_config(a.config)).logs(a.job_id))
    s = sub.add_parser("fetch", help="fetch one job's output")
    s.add_argument("stage", choices=["calibrate", "run-day"])
    s.add_argument("job_id")
    s.add_argument("--force", action="store_true")
    s.set_defaults(func=lambda a: __import__("hrvar.batch", fromlist=["job_for"]).job_for(a.stage, load_config(a.config)).fetch(a.job_id, a.force))

    argv = list(sys.argv[1:] if argv is None else argv)
    pytest_args = []
    if "test" in argv:                       # everything after `test` goes to pytest unchanged
        k = argv.index("test")
        argv, pytest_args = argv[:k + 1], argv[k + 1:]
    a = p.parse_args(argv)
    a.pytest_args = pytest_args
    a.func(a)


if __name__ == "__main__":
    main()
