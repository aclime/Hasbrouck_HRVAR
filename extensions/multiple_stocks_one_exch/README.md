# Extension 1: cross-stock information shares at 10 µs (AAPL, NVDA, SPY on NASDAQ)

**Question.** When AAPL's efficient (permanent) price moves, where does the move show up first?
Hasbrouck's paper measures price discovery between quote sources for *one* stock. This
extension asks how much of AAPL's and NVDA's efficient-price variance is first impounded in:

- the same stock's quotes on **other venues** (own rest of market),
- the **other stock's** quotes on other venues, and
- the **other stock's** quotes on **NASDAQ**.

It extends Hasbrouck, *Price Discovery in High Resolution* (Journal of Financial Econometrics,
2021), to a 12-variable VECM at 10 µs resolution. Each trading day is estimated separately, with
within-day confidence intervals, over a first run of 10 days.

The full specification is
[Claude Code Spec Cross-Stock Information Shares at 10 µs (AAPL, NVDA, SPY on NAS.pdf](<Claude Code Spec Cross-Stock Information Shares at 10 µs (AAPL, NVDA, SPY on NAS.pdf>).
This README explains the analysis and how to run it. The [assumptions and deviations](#deviations-from-the-spec-and-assumptions)
section lists every place the code departs from the spec or fills a gap in it.

For the Python environment, `~/.pgpass` and how WRDS batch jobs work, see the
[project README](../../README.md) and the [replication README](../../replication/README.md).

## The analysis

### 1. Data: participant-time quotes, cleaned

TAQ quotes (`taqm_YYYY.cqm_YYYYMMDD` on WRDS) are pulled for the three **system** symbols (AAPL,
NVDA, SPY) and the three **burst** ETFs (IVV, VOO, XLK). Every time is the **participant
(exchange matching-engine) timestamp**, never the SIP timestamp. Cleaning follows the spec's
seven rules in order:

1. empty suffix;
2. drop missing participant times;
3. drop cancelled quotes and quotes that aren't firm and regular;
4. drop one-sided quotes and quotes crossed within a venue;
5. drop FINRA ADF / non-exchange codes;
6. sort by participant time and sequence number, keeping the last record when one venue has
   several at the same time;
7. keep 09:44:50–16:00.

Days with a halt, an LULD pause, a market-wide circuit breaker or a 60 s quote gap are dropped.
Prices are logs.

### 2. NASDAQ and a Carteret-adjusted rest of market

For each system symbol there are two quote pairs:

- **Q**: the NASDAQ bid and ask.
- **R**: the rest of market (ROM) as seen from NASDAQ's data center in Carteret. Every other
  venue's quotes are shifted by that venue's delay δ_v, then ROM bid = max and ROM ask = min
  across venues.

That gives 12 prices in a fixed order (AAPL-Q, AAPL-R, NVDA-Q, NVDA-R, SPY-Q, SPY-R; bid then
ask) and six quote groups.

### 3. Latency calibration

δ_v is the earliest time after a quote change at venue v that NASDAQ's quotes can respond. It is
estimated from the data, not assumed:

- For each symbol, day and venue, a 4-variable VECM (NASDAQ bid/ask, v bid/ask) is fitted at 1 µs.
- The onset of NASDAQ's impulse response to a shock in v's quotes gives δ_v for that symbol-day.
- δ_v is the median over symbols and days, then frozen in `results/latency.parquet`.
- An event-based measure (how long NASDAQ takes to match a new national best set at v) cross-checks it.
- IEX's 350 µs speed bump should appear in its δ without being hard-coded.

### 4. Burst regimes

Each 10 µs interval is labelled:

- **market burst**: IVV and VOO midquotes move the same way within 50 µs;
- **sector burst**: XLK moves without the market ETFs;
- **calm**: everything else.

The labels come from the same Carteret-shifted, participant-time NBBOs. The VECM coefficients
are estimated once per day. Only the innovation covariance Ω differs by regime (Ω_all, Ω_calm,
Ω_market, Ω_sector). The ETFs never enter the VECM.

### 5. The VECM

The model is Δp_t = c + α z̃_{t−1} + Σ_b Γ_b x_{t,b} + e_t, with:

- **9 prespecified cointegrating vectors**: Qbid−Qask, Rbid−Rask and Qbid−Rbid for each
  security, none linking securities. This leaves 3 common trends, one efficient price per security.
- **HAR lag blocks** x_{t,b} that double in width ({1}, {2}, {3,4}, {5..8}, …) out to 10 s =
  10⁶ lags. That is B = 21 blocks and 262 regressors per equation.

At 10 µs a day has 2.25 × 10⁹ intervals, so no array is ever built over the grid. OLS runs from
the cross-product matrices W'W, W'Y and Y'Y, which are computed exactly from the price-change
events:

- lag moments S(k) come from all event pairs within 10 s (a numba loop);
- block sums of S are taken over each block pair's lag range;
- exact edge terms are added at the two ends of the sample;
- error-correction terms come from the cumulative integral of z̃.

Intraday release windows (`events.csv` masks) are subtracted as exact window cross-products.
This is the same idea as Hasbrouck's sparse MATLAB code and `replication/mvar.py`.

### 6. Long-run impacts and information shares

- Γ(1) = I − Σ_b |L_b| Γ_b and C = β⊥(α⊥'Γ(1)β⊥)⁻¹α⊥' (Granger representation).
- ψ_s, the row of C for security s, is its efficient price's long-run impact vector.
- For each regime, each efficient price's variance ψ_s Ω_r ψ_s' is split among the 6 quote
  groups under all **6! = 720 group orderings** (Cholesky).
- The minimum and maximum over orderings are the bounds. Their midpoint is the plotted summary.

### 7. Confidence intervals

The whole model is re-estimated on 8 non-overlapping intraday blocks of about 47 minutes.

- SE = sd(block estimates)/√K.
- CI = estimate ± t₇ × SE at 68% and 95%, clipped to [0, 1] and flagged when clipped.
- The 10-day mean of each midpoint also gets a Newey–West SE (2 lags), labelled indicative.

**Bounds are not uncertainty.** The lower-to-upper range is correlation the data can't
attribute. The CIs are sampling error. They are kept separate in tables and plots.

## Folder layout

```
extensions/multiple_stocks_one_exch/
├── README.md               this file
├── Claude Code Spec ... .pdf   the specification
├── config.yaml             every setting (spec defaults verbatim, then added settings)
├── events.csv              hand-curated event file (drop_day, drop_day_and_next, mask, flag)
├── requirements.txt        extra Python packages
├── cross_stock.py          command line (run from the repo root)
├── hrvar/                  the package
│   ├── config.py           config.yaml loading, output and cache paths
│   ├── calendar.py         day selection, events.csv actions, masks, flags, range extension
│   ├── io_taq.py           pull and cache raw cqm quotes per symbol-day (parquet)
│   ├── clean.py            the 7 cleaning rules, halt checks, log prices
│   ├── venues.py           per-venue step series
│   ├── latency.py          calibration VECMs, onset, cross-check, pooling, fallback
│   ├── rom.py              Carteret-shifted ROM, burst-ETF NBBO midquotes, lock/cross share
│   ├── grid.py             event lists on the grid ("atoms")
│   ├── crossprod.py        S(k) event pairs (numba), block sums, edge terms, EC terms
│   ├── vecm.py             OLS, unpacking, Ω, impulse responses
│   ├── regimes.py          burst detection, regime intervals and cross-products, validation
│   ├── longrun.py          Γ(1), α⊥, C, ψ
│   ├── infoshare.py        720 group orderings, bounds
│   ├── ci.py               intraday blocks, SEs, t intervals, Newey–West
│   ├── plots.py            the 8 figures
│   ├── run_day.py          one day end to end (also `python -m hrvar.run_day`)
│   ├── aggregate.py        combine days, summary, figures, REPORT.md, latency pooling
│   └── batch.py            WRDS Cloud jobs, one per day (built on replication/wrds_batch.py)
└── tests/                  pytest: tests 1–4 of the spec, plus a synthetic-TAQ generator
```

Generated (in `.gitignore`, because they are derived from TAQ): `results/`, `figures/`,
`output/` (fetched WRDS jobs), `cache/`, `REPORT.md`.

### What is reused from `replication/`

Everything below is imported. Nothing in `replication/` is modified.

| Replication code | Used for |
|---|---|
| `taq_queries.get_db`, `cqm_exists`, `_sql_list` | WRDS connection (via `~/.pgpass`), missing-table check, SQL quoting |
| `wrds_batch.BatchJob` | SSH connection sharing, `setup`, `status`, `logs`, `fetch`; subclassed in `hrvar/batch.py` to sync this folder and submit one job per day |
| `wrds_job.sh` | the Grid Engine wrapper every job runs |
| `mvar.null_space` | α⊥ (MATLAB's `null`) |
| `random_walk.RandomWalkDecomp` | cross-check of the group bounds in test 3 |
| `nbbo.build_nbbo`, `mvar.PDLVECM` | the reference designs for `rom.py` and `crossprod.py` |

## Dependencies

On top of the repo's [requirements.txt](../../requirements.txt), this extension needs:

| Package | Why |
|---|---|
| `numba` | the event-pair loop and the other kernels (the code runs without it, far too slowly for real days) |
| `scipy` | Cholesky solve, condition number, t quantiles |
| `pyarrow` | parquet caches and results |
| `pyyaml` | `config.yaml` |
| `pytest` | tests 1–4 |
| `pandas_market_calendars` | NYSE trading days and early closes (optional: a hard-coded 2025–2027 list is the fallback) |

They are listed in [requirements.txt](requirements.txt). Two compatibility notes:

- **numba vs. numpy.** On an Intel Mac with Python 3.13, the newest numba with prebuilt wheels
  is 0.61.2. It needs **numpy < 2.3**, while the repo's `env` pins numpy 2.5.5. Newer numba
  versions have no Intel-Mac wheels and fail to build from source. Use a separate venv for this
  extension (step 1 below) so the replication keeps numpy 2.5.
- **`pandas_market_calendars` 5.7.1** declares pandas ≥ 2.3, while the repo pins pandas 2.2.3.
  It works for the calls used here, but pip reports the conflict.

On **WRDS**, the jobs run on WRDS's `python3`. `cross_stock.py setup` checks that it has scipy,
numba, pyarrow, pyyaml and matplotlib, and prints a `pip install --user` line for anything missing.

## How to run

### Overview

| Step | Command (`X` is defined below) | Where it runs | What you check |
|---|---|---|---|
| 1 | create `env_xs`, install | your Mac | packages import |
| 2 | `X test` | your Mac | tests 1–4 pass |
| 3 | `X setup` | WRDS login node | packages and `~/.pgpass` on WRDS |
| 4 | `X days` | your Mac | the 10 days and why others are dropped |
| 5 | `X venues`, `X taq-check` | your Mac, over the WRDS database | venue codes, quote conditions, halt and cancel fields, timestamp precision |
| 6 | `X submit calibrate`, `fetch-all`, `pool-latency` | WRDS jobs, then your Mac | venue delays |
| 7 | `X submit run-day ... --tag proto100` | one WRDS job | prototype at 100 µs: diagnostics, timing, figures |
| 8 | `X submit run-day --dates <day>` | one WRDS job | one day at 10 µs: wall time and memory |
| 9 | `X submit run-day` | one WRDS job per day | all days at 10 µs |
| 10 | placebo and sensitivity runs | WRDS jobs | |
| 11 | `X aggregate` | your Mac | tables, figures, `REPORT.md` |

Every command runs from the **repo root**. Define a shortcut once per terminal:

```bash
cd ~/vs_code_projects/Hasbrouck_HRVAR
source env_xs/bin/activate                 # the venv from step 1
X() { python extensions/multiple_stocks_one_exch/cross_stock.py "$@"; }
```

(`X` is a shell function so it works in zsh as well as bash.) `X --help` lists every command,
and `X <command> --help` lists its options. Type the commands below as written (`X test`, not
`$X test`).

### Before you start

- A WRDS account with access to TAQ (the `taqm_YYYY` schemas) that includes the sample dates.
  Check that WRDS already has the dates you want: TAQ is posted with a lag.
- `~/.pgpass` set up as in the [project README](../../README.md#2-wrds-account-and-pgpass).
- Your WRDS password and Duo on hand. The first WRDS command of a session asks for both, then
  reuses one SSH connection for up to 8 hours of inactivity.
- `events.csv` checked against the official calendars (BLS, BEA, Census, ISM, the Fed, company
  IR pages). The spec asks for every release date to be verified, and the ISM row is marked
  "unverified". The pipeline applies this file as is and never adds events.

### Step 1. Create the Python environment

Use a separate venv so the replication's `env` keeps numpy 2.5:

```bash
cd ~/vs_code_projects/Hasbrouck_HRVAR
python3.13 -m venv env_xs
source env_xs/bin/activate
pip install -r requirements.txt
pip install --only-binary=:all: -r extensions/multiple_stocks_one_exch/requirements.txt
python -c "import numba, scipy, pyarrow, yaml, wrds; print('ok', numba.__version__)"
```

`--only-binary=:all:` makes pip fail fast instead of trying to compile numba. Add `env_xs/` to
your global gitignore, or create the venv outside the repo.

### Step 2. Run the tests (required before any production run)

```bash
X test
```

Expect `20 passed, 1 skipped` in about a minute. The skip is test 1 on real data. It needs a
cached day and the venue delays, so run it after step 6:

```bash
CROSS_STOCK_TEST_DATE=2026-09-17 X test -k real_day
```

Don't continue if anything fails.

### Step 3. Connect to WRDS and check its Python

```bash
X setup
```

This logs in (password + Duo) and runs the replication's checks: Python, numpy, pandas and wrds
on WRDS, and `~/.pgpass` in your WRDS home (it offers to copy yours if it's missing). It then
checks the extension's packages. If any show `MISSING`, install them on WRDS:

```bash
ssh <your_wrds_username>@wrds-cloud.wharton.upenn.edu 'python3 -m pip install --user numba pyarrow pyyaml'
```

and run `X setup` again. Jobs request 8 cores and 6 GB per core (48 GB, the WRDS maximum).
Change `batch.cores` and `batch.mem_per_core` in `config.yaml` to request less.

### Step 4. Pick the trading days

```bash
X days
```

This writes `results/days_used.csv` and prints the usable days. With the default config and
`events.csv` you should see **10 days: Sep 17, 18, 21, 22, 23, 24, 25, 28, 29 and Oct 1, 2026**:

- Sep 30 is dropped (`dates.exclude` and the PCE/GDP release);
- Sep 18 is flagged (quad witching), drawn with hollow markers;
- Sep 24, Sep 29 and Oct 1 have their 10:00 releases masked from 09:59:00 to 10:05:10.

If too few days remain, the end date is extended one trading day at a time, at most
`dates.max_extend_days` (10). Beyond that the command stops with `ASK:` and you choose a new range.
To change the sample, edit `dates` in `config.yaml` and rerun.

### Step 5. Check the TAQ data on one day

These two commands pull one day of quotes for all six symbols over the `wrds` connection. They
take a few minutes and cache the quotes in `extensions/multiple_stocks_one_exch/cache/raw/`, so
later local commands reuse them.

```bash
X venues --date 2026-09-17
X taq-check --date 2026-09-17
```

**`venues`** lists each symbol's venue codes with their names (from `venue_names` in
`config.yaml`) and their role in the analysis. Check:

- AAPL and NVDA show NASDAQ as **Q** (NASDAQ-C, Tape C). SPY, IVV, VOO and XLK show it as **T**
  (NASDAQ-A,B, Tapes A/B). Both codes are in `nasdaq_codes`, so either works.
- **D** (ADF), **E** and **S** (CTS) show as `excluded`.
- No code prints `?`. A `?` is a venue missing from `venue_names` (for example an exchange that
  launched recently). Add it to `venue_names`, and to `exclude_venue_codes` if it isn't an exchange.

| Code | Venue | Role | | Code | Venue | Role |
|---|---|---|---|---|---|---|
| Q | NASDAQ-C | NASDAQ | | K | Cboe EDGX | rest of market |
| T | NASDAQ-A,B | NASDAQ | | L | LTSE | rest of market |
| A | NYSE American | rest of market | | M | NYSE Chicago | rest of market |
| B | NASDAQ OMX BX | rest of market (Carteret) | | N | NYSE | rest of market |
| C | NYSE National | rest of market | | P | NYSE Arca | rest of market |
| G | 24X | rest of market | | U | MEMX | rest of market |
| H | MIAX | rest of market | | V | IEX | rest of market |
| I | ISE | rest of market | | W | CBSX | rest of market |
| J | Cboe EDGA | rest of market | | X | NASDAQ OMX PSX | rest of market (Carteret) |
| D | ADF | excluded | | Y | Cboe BYX | rest of market |
| E | (non-exchange) | excluded | | Z | Cboe BZX | rest of market |
| S | CTS | excluded | | | | |

**`taq-check`** prints:

1. Each column the pipeline uses with its database type, or `MISSING`. Required columns:
   `sym_root, ex, bid, bidsiz, ask, asksiz, qu_seqnum, time_m, part_time`. Optional:
   `part_time_nano, sym_suffix, qu_cond, qu_cancel, secstat_ind, luld_bbo_indicator, natl_bbo_luld,
   natbbo_ind`. The other columns in the table are listed too. All of these appear in the WRDS data
   dictionary for `taqm_2026.cqm_2026`: `time_m` and `part_time` are `Time` (microseconds),
   `part_time_nano` is an Int16 nanosecond offset, and the indicators are Char(1).
2. For each symbol, its quote-condition counts with names and whether each is kept. The names
   come from the Daily TAQ Client Spec v4.0 codes in `config.yaml`: **UTP** codes for AAPL and NVDA,
   **CTA** codes for SPY, IVV, VOO and XLK. Only `R` (regular two-sided) is kept in both plans.
3. The values of `qu_cancel`, `secstat_ind`, `luld_bbo_indicator`, `natl_bbo_luld`, `natbbo_ind`
   and `sym_suffix`.
4. The range of `part_time_nano` (expect 0–999; it breaks ties within a microsecond when sorting).
5. The share of missing `part_time` values, and its precision. A share near 0.1 for "whole 10 µs"
   means real microsecond timestamps, so calibration runs on a 1 µs grid; near 1.0 means
   10 µs or coarser.

What to check and change in `config.yaml`:

| If `taq-check` shows | Do this |
|---|---|
| a required column `MISSING`, or `time_m`/`part_time` not a `time` type | stop and tell me: the SQL in `io_taq.py` assumes PostgreSQL `time` columns |
| most quotes have a blank or other `qu_cond`, not `R` | the condition codes differ in this period: adjust `cleaning.keep_quote_conditions` |
| `qu_cancel` values other than blank for normal quotes | adjust `cleaning.cancel_column` handling (any non-blank value currently drops the quote) |
| `secstat_ind` halt codes other than `2` (check the Daily TAQ Client Spec's Security Status Indicator list) | set `cleaning.halt_indicators` |
| `natl_bbo_luld` / `luld_bbo_indicator` values on a day you know had an LULD pause | add the pause code to `cleaning.halt_indicators` (they are logged, not used, by default) |
| `part_time_nano` outside 0–999 | tell me: the offset isn't what the dictionary suggests |
| `sym_suffix` non-blank values | none needed: suffixed share classes are filtered in the SQL |

### Step 6. Latency calibration on all days

```bash
X submit calibrate          # one job per usable day; prints each job id
X status                    # qstat: queued (qw) / running (r)
X logs calibrate <job id>   # a job's log
X fetch-all calibrate       # copies finished jobs to output/calibrate/<job id>/
X pool-latency              # -> results/latency.parquet
```

Each job pulls the day's quotes (cached on WRDS scratch for the later jobs), cleans them, screens
the day for halts, and fits one 4-variable calibration VECM per symbol and venue on a 1 µs grid.
On synthetic data a day took about 4 minutes on a laptop; real days have more quotes and venues.
The submitted job ids are kept in `output/calibrate/submitted.csv`. `fetch-all` skips jobs it
already fetched, so run it again until every day is in. Fetch within 7 days: WRDS clears scratch.

`pool-latency` prints the pooled table (also in `results/diagnostics/latency_pooled.csv`, with
every symbol-day estimate in `latency_by_day.csv`). Check:

- **B (BX) and X (PSX)** are in Carteret with NASDAQ and should be near 0; `carteret_flag` marks them if not.
- **V (IEX)** should be roughly 350 µs above the other Secaucus venues (its speed bump).
- `range_flag`: a venue whose estimates range more than 20 µs across days.
- `xc_p1_us_median`, `xc_p5_us_median`: the event-based cross-check. The delay should sit near
  these lower percentiles.
- `source`: `estimated`, `fallback:<site>` (too few quote changes; the median of its data-center
  group from `latency.venue_site_fallback`), or `excluded` (left out of ROM). To keep a thin venue
  instead of excluding it, fill in `venue_site_fallback` (a commented example is in `config.yaml`)
  and rerun `pool-latency`.

Then rerun `X days`. If a calibration job found a halt, that day is dropped and the range
extended. Calibrate any new days (`X submit calibrate --dates <new days>`, then fetch and pool again).

### Step 7. Prototype: one day at 100 µs

```bash
X submit run-day --dates 2026-09-17 -- --resolution-us 100 --tag proto100
X fetch-all run-day
X aggregate --tag proto100          # results/is_daily_proto100.*, figures/proto100/
```

Options after `--` go to `run-day` (see the [options](#run-day-options)). Look at:

- `results/diagnostics/2026-09-17_proto100/` (the output section lists every file). In
  particular: `model_checks.json` (all `omega_pd` true, `C_rows_equal` true, α's singular values
  not near 0), `event_counts.csv` (no series with almost no events), `lock_cross.csv`, `clean_steps.csv`.
- `results/diagnostics/bursts_2026-09-17_proto100.csv`: regime time shares (bursts should be a
  small share of the day), and market windows with more AAPL/NVDA/SPY quote moves than calm time.
- `timing.csv` in the same folder: wall time and peak memory per stage.
- The 8 figures in `figures/proto100/`.

### Step 8. One day at 10 µs

```bash
X submit run-day --dates 2026-09-17
X fetch-all run-day
```

Open `results/diagnostics/2026-09-17_main/timing.csv`. The `cross_products` stage dominates. One
job covers the full day and the 8 CI blocks (the day's moments are the sum of the blocks'). The
log reports the number of event pairs within 10 s and warns above 5 × 10⁹. If the day takes
**more than about 6 hours**, the spec's options are fewer CI blocks or a shorter maximum lag:

```bash
X submit run-day -- --n-blocks 6
X submit run-day -- --max-lag-s 5
```

### Step 9. All days at 10 µs

```bash
X submit run-day            # every usable day, one job each (the day from step 8 is resubmitted)
X fetch-all run-day
```

To skip the day already done, list the others: `X submit run-day --dates 2026-09-18 2026-09-21 ...`.
A day dropped for a halt writes `status.json` with the reason and no estimates. Rerun `X days`,
and if the range was extended, calibrate and estimate the new day.

### Step 10. Placebo and sensitivity runs

```bash
X submit run-day --dates 2026-09-17 2026-09-21 -- --placebo-shift NVDA:5 --tag placebo
X submit run-day --dates 2026-09-17 2026-09-21 -- --placebo-shift NVDA:15 --tag placebo15
X submit run-day --dates 2026-09-17 -- --blocks finer --tag finer
X submit run-day --dates 2026-09-17 -- --burst-window-us 100 --tag burst100
X submit run-day --dates 2026-09-17 -- --delta-scale 0.5 --tag delta050
X submit run-day --dates 2026-09-17 -- --delta-scale 1.5 --tag delta150
X fetch-all run-day
```

The 15 s placebo goes beyond the 10 s maximum lag; see [reading the placebo](#tests).
`REPORT.md` compares every run against the main one.

### Step 11. Aggregate and read the results

```bash
X aggregate
```

This writes `results/is_daily.parquet` (and `.csv`), `results/summary_10day.csv`, the 8 figures
in `figures/`, and `REPORT.md`. It warns about any usable day with no results yet. Read
`REPORT.md` first: it lists the days, every assumption, the venue delays, model checks, timings,
the placebo and sensitivity comparisons, and the caveats.

### Re-running, resuming and troubleshooting

- **Resume.** Raw quotes are cached per symbol-day (on WRDS: `/scratch/<group>/<user>/crossstock_cache`;
  locally: `cache/`). Each CI block's moment matrices are cached under the same root, keyed on
  every setting that changes them. A job that dies partway resumes from the finished blocks when
  resubmitted. A changed setting never reuses stale blocks.
- **A failed job.** `X logs run-day <job id>` shows the traceback. `X fetch run-day <job id> --force`
  fetches a job without `_SUCCESS`.
- **Two copies of a day.** `aggregate` uses the most recent copy of each date and tag across
  `results/` and `output/*/`. Delete an old `output/run-day/<job id>/` folder to drop it.
- **Changing `config.yaml` or `events.csv`.** `submit` copies both to WRDS each time, along with
  `results/latency.parquet`. Changing venue delays means rerunning `pool-latency` and then `run-day`.
- **Closing the SSH connection.** `X disconnect`.

### Running without WRDS jobs

`calibrate` and `run-day` are what the jobs run. They also work directly wherever `~/.pgpass`
reaches the WRDS database: an interactive WRDS session (`ssh` to WRDS, then `qrsh`) or your Mac
for small tests. Locally their output goes to `extensions/multiple_stocks_one_exch/results/`.

```bash
X calibrate --date 2026-09-17
X run-day --date 2026-09-17 --resolution-us 1000 --max-lag-s 1 --tag quick
```

From inside `extensions/multiple_stocks_one_exch/`, `python -m hrvar.run_day --date 2026-09-17`
is the same as `run-day`.

### Dry run on synthetic data (no WRDS needed)

To try every stage on your Mac first, generate TAQ-format quotes with known venue delays and
point a copy of the config at them:

```bash
D=/tmp/xs_dry && mkdir -p $D
python extensions/multiple_stocks_one_exch/tests/synthetic_taq.py --cache-dir $D/cache --dates 2026-09-17 2026-09-18 2026-09-21
python - <<PY
import yaml
c = yaml.safe_load(open("extensions/multiple_stocks_one_exch/config.yaml"))
c["output"] = {"results_dir": "$D/results", "figures_dir": "$D/figures", "report": "$D/REPORT.md"}
c["taq"]["cache_dir"] = "$D/cache"
c["events"]["file"] = "$PWD/extensions/multiple_stocks_one_exch/events.csv"
c["dates"].update({"start": "2026-09-17", "end": "2026-09-21", "target_days": 3, "exclude": []})
yaml.safe_dump(c, open("$D/config.yaml", "w"), sort_keys=False)
PY
X() { python extensions/multiple_stocks_one_exch/cross_stock.py --config $D/config.yaml "$@"; }
X calibrate --date 2026-09-17 2026-09-18 2026-09-21      # ~4 min per day
X pool-latency                                         # delays near B 3, Z 95, K 100, N/P 190, V 430 µs (less up to 3 µs of jitter)
X run-day --date 2026-09-17 2026-09-18 2026-09-21 --resolution-us 100
X aggregate                                            # $D/figures, $D/REPORT.md
```

### `run-day` options

| Option | Default | Use |
|---|---|---|
| `--date` | (required) | one or more dates (`submit` passes one per job) |
| `--tag` | `main` | label for the run's outputs; `aggregate` builds the main tables from `main` |
| `--resolution-us` | 10 | grid resolution (prototype: 100) |
| `--max-lag-s` | 10 | maximum lag |
| `--blocks` | `doubling` | `finer` = first 8 lags individually, then doubling |
| `--burst-window-us` | 50 | burst window sensitivity (100) |
| `--n-blocks` | 8 | intraday blocks for the CIs |
| `--delta-scale` | 1.0 | scale every venue delay (0.5, 1.5) |
| `--placebo-shift` | none | e.g. `NVDA:5`: NVDA's quotes 5 s later |
| `--output-dir` | `results/` (or `$OUT_DIR` in a job) | where results go |
| `--config` | `config.yaml` | another config file |

## Outputs

| File | Contents |
|---|---|
| `results/is_daily.parquet` (+ `.csv`) | one row per date × regime × efficient price × group: `lower`, `upper`, `midpoint`, `se_lower`, `se_upper`, `se_mid`, `ci68_lo/hi`, `ci95_lo/hi`, `lower_ci95_lo`, `upper_ci95_hi`, `n_blocks_used`, `clipped`, `sigma2_w`, `T_r`, `n_events`, `is_flagged`, `flag_reason` |
| `results/summary_10day.csv` | 10-day mean midpoint of each plotted series and regime, with its Newey–West SE |
| `results/latency.parquet` | frozen δ_v per venue (code and name): estimate, source (estimated / fallback / excluded), spread, flags, cross-check percentiles |
| `results/days_used.csv` | every candidate day, used or dropped, and why; flags and masks |
| `results/diagnostics/` | per day and run (`<date>_<tag>/`): cleaning drop shares by step and venue, quote conditions, halt-indicator values, delays used, event counts for the 12 series, ROM lock/cross shares, masked time, `model_checks.json` (cond(W'W), α singular values, C-row equality, Ω positive definite), timings and peak memory. `bursts_<date>.csv` holds regime time shares, burst rates after releases and quote-move rates. Also `latency_by_day.csv` and `latency_pooled.csv`. |
| `figures/<stock>_<regime>.png/.pdf` | 8 figures (AAPL, NVDA × calm, all, market, sector). Each has 3 panels (own ROM, other stock's ROM, other stock's NASDAQ, as shares of the stock's efficient price), 68%/95% bands and dashed bounds. Flagged days use hollow markers. |
| `REPORT.md` | days used and dropped, every assumption, venue delays, the 10-day summary, model checks, timings, placebo and sensitivity comparisons, caveats |
| `output/<stage>/<job id>/` | fetched WRDS jobs (`aggregate` reads them directly) |

## Deviations from the spec and assumptions

All of these are also listed in `REPORT.md`.

1. **Latency onset is measured on the one-step response.** The spec defines the onset as the
   first lag where the *cumulative* response reaches 5% of its 10 ms value. The error-correction
   term adds a small response at every lag from 1 on, and the cumulative rule integrates it. On
   simulated venues with known delays of 60, 120 and 350 µs, it returned about 55, 103 and 113
   µs, so IEX's bump would vanish. The incremental rule (the first lag whose one-step response
   reaches 5% of the 10 ms value) returned 59, 120 and 350. Both are recorded per estimate;
   `latency_extra.onset_measure: cumulative` restores the spec's rule.
2. **Calibration lags are individual up to 1 ms**, then doubling blocks to 50 ms. With the
   doubling scheme, lags 65–128 share one coefficient and a 120 µs onset can't be resolved
   (test 4 requires one grid step).
3. **Block sums of S(k)** use exact trapezoid weights over each block pair's lag range: the
   spec's C₂ identity with a local origin. Global prefix sums at lags up to 10⁶ would lose about
   six digits to cancellation.
4. **Edge terms** are handled by anchoring S(k) on the first event of each pair inside the
   sample. y'x needs no correction, x'x is corrected exactly over the 10 s at each end, and the
   blocks' S add up to the day's S by construction.
5. **One day mean for z** in the day fit and all 8 blocks. With an intercept in every equation
   this changes only the intercepts, and it makes the day's moments the sum of the blocks'.
6. **Each venue's prevailing quote at 09:44:50 is carried in.** The spec keeps records from
   09:44:50 only, which would leave venues undefined until their first update.
7. **Calibration ignores the intraday release masks** (it measures physical latency over the
   whole session).
8. **Ω_all is the OLS covariance** (divisor T − m); the regime Ωs use T_r. Shares don't depend
   on the divisor.
9. **Test 1 on real data is opt-in.** The always-run version uses synthetic quotes of the same
   size (30 minutes at 1 ms, 1 s of lags, 12 series). After a day is cached, set
   `CROSS_STOCK_TEST_DATE=YYYY-MM-DD` to also run it on real data, mid-day start included.
10. **Test 4 simulates two-way information flow.** A venue that only copies NASDAQ with a delay
    carries no news for NASDAQ to respond to. In the test, news originates at either venue and
    reaches the other after 120 µs plus jitter.

Items the spec marks **verify** must be checked against the TAQ documentation and the data before
the production run. The code reads them from `config.yaml` and logs what it finds:

- column names (`schema`);
- venue codes (`venues`);
- regular quote conditions (`diagnostics/.../quote_conditions.csv`);
- halt indicators (`halt_indicators.json`);
- every date in `events.csv`.

## Tests

`X test` runs tests 1–4 of the spec. All must pass before a production run.

| Test | Checks |
|---|---|
| [test_1_sparse_dense.py](tests/test_1_sparse_dense.py) | Sparse W'W, W'Y, G and Ω match a dense design matrix to 10⁻⁸ in correlation units: 30 min at 1 ms with 1 s of lags; a mid-day start; windows where edge terms dominate (and fail without the correction); masks; blocks adding up; finer blocks; the sparse edge path used by calibration. |
| [test_2_simulation.py](tests/test_2_simulation.py) | A simulated 2-security VECM with cross-security lead–lag and two regimes: ψ, the bounds and the regime Ωs are recovered. Closed-form C matches forward iteration. With diagonal Ω the bounds collapse to a point. |
| [test_3_infoshare_algebra.py](tests/test_3_infoshare_algebra.py) | Shares sum to 1 under all 720 orderings, group totals don't depend on order inside a group, the (1 ± ρ)/2 closed form holds, and singletons match `replication/random_walk.py`. |
| [test_4_latency.py](tests/test_4_latency.py) | Simulated venues with 120, 60 and 350 µs delays are recovered within one 1 µs step; the event cross-check's 5th percentile sits at the delay. |

Test 5 (placebo) runs after the main run, as above. Its result goes in `REPORT.md`.

**Reading the placebo.** Shifting NVDA's quotes 5 s *later* removes NVDA's share of AAPL's
efficient price, as the spec expects. It does not remove AAPL's share of NVDA's: AAPL's quotes
now lead NVDA's by 5 s, which is inside the 10 s lag window, so common market and sector news
still flows from AAPL to NVDA. The synthetic dry run showed exactly this (NVDA in m_AAPL fell from
0.5% to 0.03%; AAPL in m_NVDA stayed near 0.4%). For a placebo that is clean in both directions,
also run a shift longer than the maximum lag, e.g. `--placebo-shift NVDA:15 --tag placebo15`.

## Mapping to Hasbrouck's code

| This extension | Hasbrouck (HRVAR_V01) / replication |
|---|---|
| `io_taq.py`, `clean.py`, `rom.py` | `taqExtract01.sas` (`%buildNBBO`); `replication/nbbo.py` |
| `crossprod.py`, `vecm.py` | `mClasses/` sparse cross-products, `MVARi*.m`; `replication/mvar.py` |
| `longrun.py`, `infoshare.py` | `randomWalkDecomp`, `isBoundsGrouped`; `replication/random_walk.py` |
| `ci.py` | the Bartlett subsample logic of the paper, applied within each day |
