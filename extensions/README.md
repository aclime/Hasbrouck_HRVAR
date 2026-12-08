# Extensions of Hasbrouck, *Price Discovery in High Resolution*

This folder holds extensions of Hasbrouck's paper: new questions answered with his method
(high-resolution VECMs estimated from sparse event data, and Cholesky-bounded information
shares), built on the Python replication in [../replication/](../replication/).

The replication code is used as a reference and imported where it fits (WRDS connection and
TAQ table checks, the run log, `null_space`, the WRDS Cloud batch machinery). It is never
modified. Each extension keeps all of its own code, configuration, tests and outputs in its own
subfolder.

Set up your Python environment and `~/.pgpass` first, as described in the
[project README](../README.md#getting-started). Each extension lists any extra packages it needs.

## Extensions

### 1. Multiple stocks on one exchange: cross-stock information shares at 10 µs

How much of AAPL's and NVDA's permanent price changes first shows up in quotes of the same stock
on other venues, and in the *other* stock's quotes on NASDAQ and on other venues? This extension
estimates a 12-variable VECM at 10 µs: NASDAQ and rest-of-market quotes for AAPL, NVDA and SPY.
The rest-of-market quotes are adjusted for each venue's latency to NASDAQ's data center in
Carteret. Information shares are reported by burst regime (market, sector, calm), one estimate
per day with within-day confidence intervals.

- Folder: [multiple_stocks_one_exch/](multiple_stocks_one_exch/)
- Instructions and method: [multiple_stocks_one_exch/README.md](multiple_stocks_one_exch/README.md)
- Specification: [multiple_stocks_one_exch/Claude Code Spec Cross-Stock Information Shares at 10 µs (AAPL, NVDA, SPY on NAS.pdf](<multiple_stocks_one_exch/Claude Code Spec Cross-Stock Information Shares at 10 µs (AAPL, NVDA, SPY on NAS.pdf>)

## Adding an extension

Create `extensions/<name>/` with its own README, code, tests and a `.gitignore` for outputs
derived from TAQ data. Import shared code from `replication/` rather than copying or editing it.
`multiple_stocks_one_exch/hrvar/batch.py` shows how to reuse `replication/wrds_batch.py` for
WRDS Cloud jobs from an extension folder.
