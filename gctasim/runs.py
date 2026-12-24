"""Every run gets its own folder, runs/YYYYMMDDHHMMSS-name/, holding:
  params.json   all parameters, seeds, command line, and code version
  output.txt    whatever the run printed
  progress.txt  one line per finished job, with time gone and time left
  *.csv, *.png  results tables and graphs"""
import json, subprocess, sys, time
from pathlib import Path

HERE = Path(__file__).parent


def git(*args):
    r = subprocess.run(["git", *args], cwd=HERE, capture_output=True, text=True)
    return r.stdout.strip() if r.returncode == 0 else None


def _numbered(job):
    fn, k, x = job
    return k, fn(x)


class Run:
    def __init__(self, name, params, seeds, **settings):
        self.dir = HERE / "runs" / f"{time.strftime('%Y%m%d%H%M%S')}-{name}"
        self.dir.mkdir(parents=True)              # refuses to reuse a folder
        self.t0 = time.time()
        self.info = dict(name=name, params=params.asdict(), seeds=list(seeds), settings=settings,
                         command=sys.argv, commit=git("rev-parse", "HEAD"),
                         uncommitted_code=bool(git("status", "--porcelain", "--", "*.py")),
                         finished=False)
        self.write_info()

    def write_info(self):
        (self.dir / "params.json").write_text(json.dumps(self.info, indent=1))

    def print(self, *args):
        line = " ".join(map(str, args))
        print(line, flush=True)
        with open(self.dir / "output.txt", "a") as f:
            f.write(line + "\n")

    def map(self, pool, fn, jobs):
        """Run the jobs, keeping their order, and log progress to progress.txt as each one finishes."""
        t0, got = time.time(), [None] * len(jobs)
        with open(self.dir / "progress.txt", "a", buffering=1) as f:
            f.write(f"{time.strftime('%H:%M:%S')}  started, {len(jobs)} jobs\n")
            for n, (k, x) in enumerate(pool.imap_unordered(_numbered, [(fn, k, j) for k, j in enumerate(jobs)]), 1):
                got[k], gone = x, time.time() - t0
                f.write(f"{time.strftime('%H:%M:%S')}  {n}/{len(jobs)}  {gone / 60:.1f} min gone, "
                        f"about {gone / n * (len(jobs) - n) / 60:.1f} left  {jobs[k]}\n")
        return got

    def table(self, df, name):
        df.to_csv(self.dir / f"{name}.csv", index=False)

    def figure(self, fig, name):
        fig.savefig(self.dir / f"{name}.png", dpi=140, bbox_inches="tight")

    def finish(self):
        self.info.update(finished=True, seconds=round(time.time() - self.t0))
        self.write_info()
        print(self.dir)
