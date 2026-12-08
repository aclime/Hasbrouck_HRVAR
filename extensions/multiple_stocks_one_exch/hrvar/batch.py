"""WRDS Cloud batch jobs, one job per trading day, built on replication/wrds_batch.py.

replication.wrds_batch.BatchJob is reused as is (SSH connection sharing, setup, status, logs,
fetch). This subclass adds the extension's files to the sync list and submits one Grid Engine
job per date with a single sync. Each job runs
    python3 extensions/multiple_stocks_one_exch/cross_stock.py <stage> --date YYYY-MM-DD [args]
through replication/wrds_job.sh, writing to $OUT_DIR = /scratch/<group>/<user>/<job name>/<id>.
Raw TAQ pulls are cached in /scratch/<group>/<user>/crossstock_cache and shared by all jobs.
Submitted job ids are recorded in output/<stage>/submitted.csv for `fetch-all`.
"""
import csv
import re
import shlex
import sys
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import List, Sequence

from hrvar import EXT_DIR, PROJECT_ROOT
from replication.wrds_batch import BatchJob

ENTRY = "extensions/multiple_stocks_one_exch/cross_stock.py"
STAGES = {"calibrate": "XScal", "run-day": "XSday"}


@dataclass
class DayBatchJob(BatchJob):
    def files_to_sync(self) -> List[str]:
        files = super().files_to_sync()
        rel = lambda p: str(p.relative_to(PROJECT_ROOT))
        files += sorted(rel(p) for p in (EXT_DIR / "hrvar").glob("*.py"))
        files += [rel(EXT_DIR / "config.yaml"), rel(EXT_DIR / "events.csv")]
        lat = EXT_DIR / "results" / "latency.parquet"
        if lat.exists():
            files.append(rel(lat))
        return list(dict.fromkeys(files))

    EXTRA_PACKAGES = ("scipy", "numba", "pyarrow", "yaml", "matplotlib")

    def setup(self):
        """The replication's checks, plus the packages this extension needs on WRDS."""
        super().setup()
        print("\n[extension] Checking scipy, numba, pyarrow, pyyaml and matplotlib on WRDS...")
        code = ("import importlib\n"
                f"for m in {list(self.EXTRA_PACKAGES)}:\n"
                "    try:\n"
                "        x = importlib.import_module(m); print(m, getattr(x, '__version__', 'ok'))\n"
                "    except Exception as e:\n"
                "        print(m, 'MISSING', e)\n")
        r = self.remote(f"python3 -c {shlex.quote(code)}", check=False)
        print("  " + (r.stdout or r.stderr).strip().replace("\n", "\n  "))
        if "MISSING" in (r.stdout or ""):
            print("  Install the missing ones in your WRDS account, e.g.\n"
                  "    ssh wrds-cloud.wharton.upenn.edu 'python3 -m pip install --user numba pyarrow pyyaml'")

    def submit_days(self, dates: Sequence, job_args: Sequence[str]) -> List[str]:
        self.sync_files()
        scratch = self.scratch_root()
        ids = []
        for d in dates:
            env = f"ENTRY_SCRIPT={self.entry_script},OUT_ROOT={scratch}"
            qsub = ["qsub", "-N", self.name, "-v", env]
            if self.cores:
                qsub += ["-pe", "onenode", str(self.cores)]
            if self.mem_per_core:
                qsub += ["-l", f"m_mem_free={self.mem_per_core}"]
            qsub += [self.job_script, *self.job_command, "--date", str(d), *job_args]
            r = self.remote(f"cd {shlex.quote(self.remote_dir)} && {shlex.join(qsub)}")
            m = re.search(r"Your job (\d+)", r.stdout)
            if not m:
                sys.exit(f"Couldn't find the job ID in the qsub output:\n{r.stdout}{r.stderr}")
            ids.append(m.group(1))
            self._record(d, m.group(1), job_args)
            print(f"{d}: submitted job {m.group(1)}")
        print(f"Check with: python {ENTRY} status; collect with: python {ENTRY} fetch-all {self.job_command[0]}")
        return ids

    def _record(self, d, job_id, job_args):
        path = Path(self.local_output_dir) / "submitted.csv"
        path.parent.mkdir(parents=True, exist_ok=True)
        new = not path.exists()
        with open(path, "a", newline="") as f:
            w = csv.writer(f)
            if new:
                w.writerow(["date", "job_id", "submitted", "args"])
            w.writerow([str(d), job_id, datetime.now().isoformat(timespec="seconds"), " ".join(job_args)])

    def submitted(self) -> List[dict]:
        path = Path(self.local_output_dir) / "submitted.csv"
        if not path.exists():
            return []
        with open(path) as f:
            return list(csv.DictReader(f))


def job_for(stage: str, cfg) -> DayBatchJob:
    b = cfg.get("batch", {})
    return DayBatchJob(
        name=STAGES[stage],
        entry_script=ENTRY,
        local_output_dir=EXT_DIR / "output" / stage,
        extra_files=("blacklist_files/missing_days_cqm.txt",),
        job_command=(stage,),
        cores=b.get("cores"),
        mem_per_core=b.get("mem_per_core"),
        notify_email=None,
        dropbox_dir=None,
    )
