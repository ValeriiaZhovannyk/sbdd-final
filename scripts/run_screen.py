"""Virtual screen of the prepared Enamine set against one target.

Built to run unattended on a second machine while that machine stays usable:
every worker is `nice`d, cores are deliberately left free, the run is resumable
after a Ctrl-C or a reboot, and results are flushed per ligand so a kill never
costs more than the ligands in flight.

    uv run python scripts/run_screen.py --target TSSK6

Background it and keep working:

    # Linux / macOS
    nohup uv run python scripts/run_screen.py --target TSSK6 \\
        > results/screen_TSSK6.log 2>&1 &

    # Windows PowerShell - `nohup` does not exist there
    Start-Process -NoNewWindow uv `
        -ArgumentList "run","python","scripts/run_screen.py","--target","TSSK6" `
        -RedirectStandardOutput results\\screen_TSSK6.log `
        -RedirectStandardError  results\\screen_TSSK6.err

Windows works, with two differences handled by the script: there is no
`os.nice`, so `--nice` is mapped onto a Windows priority class instead
(BELOW_NORMAL, or IDLE at `--nice 15`+), and core counting falls back to
`os.cpu_count()`. Vina ships a Windows binary; `shutil.which` finds `vina.exe`
via PATHEXT.

## About GPUs, and Apple Silicon in particular

**AutoDock Vina has no GPU mode and MPS does not apply to it.** `vina --help`
exposes no device flag; the only parallelism it offers is `--cpu`, which is
CPU threads. MPS is Apple's *machine-learning* backend (PyTorch/TensorFlow) and
nothing in the Vina code path can use it. The GPU forks that do exist are
third-party and none is a safe bet here: Vina-GPU is OpenCL and its own
repository says macOS is not recommended and not fully tested (Apple deprecated
OpenCL in favour of Metal), Uni-Dock is CUDA-only so NVIDIA-only, and VinaMetal
is an unaffiliated Metal project whose maintenance this project has not
assessed.

So on an M1 this screen runs on the **CPU**, and what actually has to differ by
platform is how cores are counted, not which device is used:

- **Apple Silicon has performance and efficiency cores**, and the E-cores are
  much slower. Filling the pool by total core count would leave the run paced by
  its slowest workers, so on arm64 macOS the default pool is sized from
  `hw.perflevel0.logicalcpu` (P-cores) rather than `hw.logicalcpu`.
- Linux sizes from the process's CPU affinity mask, which respects cgroup and
  `taskset` limits that `os.cpu_count()` ignores.

`--jobs` overrides the detection on either platform.

## Reproducibility

Each ligand gets `--cpu 1`, so the thread count is fixed at 1 regardless of the
machine. That matters: Vina's `--seed` is only reproducible for a fixed binary
version *and* a fixed thread count, so the four-core runs earlier in this
project are reproducible only on this machine, whereas this screen is
reproducible anywhere the same Vina version is installed. The script records the
version it ran with and refuses to mix versions into one results file.

Output: results/screen_<TARGET>.csv   (one row per ligand, appended)
        results/screen_<TARGET>_poses/<catalog_id>.pdbqt
"""
import argparse
import csv
import os
import platform
import shutil
import signal
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PREPARED = ROOT / "data/prepared"
LIGANDS = ROOT / "data/enamine/screen_pdbqt"
RESULTS = ROOT / "results"

EXHAUSTIVENESS = 8      # Vina's default; standard for screening triage
NUM_MODES = 3           # only the best score ranks, but keep a little geometry
ENERGY_RANGE = 3
SEED = 42

_stop = threading.Event()
FIELDS = ["catalog_id", "best_score", "n_modes", "scores", "seconds", "status"]


# ------------------------------------------------------------------ platform
def detect_cores() -> tuple[int, str]:
    """Usable cores, and a human description of how they were counted."""
    sysname, machine = platform.system(), platform.machine()
    if sysname == "Darwin":
        def sysctl(key):
            try:
                out = subprocess.run(["sysctl", "-n", key], capture_output=True,
                                     text=True, timeout=5)
                return int(out.stdout.strip()) if out.returncode == 0 else 0
            except Exception:                                   # noqa: BLE001
                return 0
        total = sysctl("hw.logicalcpu") or os.cpu_count() or 1
        if machine == "arm64":
            perf = sysctl("hw.perflevel0.logicalcpu")
            eff = sysctl("hw.perflevel1.logicalcpu")
            if perf:
                return perf, (f"macOS/{machine}: {perf} performance cores "
                              f"(+{eff} efficiency cores not counted - they are "
                              f"much slower and would pace the pool)")
        return total, f"macOS/{machine}: {total} logical cores"
    if hasattr(os, "sched_getaffinity"):
        n = len(os.sched_getaffinity(0))
        return n, (f"{sysname}/{machine}: {n} cores in this process's affinity "
                   f"mask (respects taskset/cgroup limits)")
    n = os.cpu_count() or 1
    if sysname == "Windows":
        return n, (f"Windows/{machine}: {n} logical processors "
                   f"(os.cpu_count; Windows has no affinity-mask equivalent "
                   f"here)")
    return n, f"{sysname}/{machine}: {n} cores"


def vina_binary(explicit: str | None) -> tuple[str, str]:
    exe = explicit or shutil.which("vina")
    if exe is None:
        sys.exit("vina not found on PATH. Install the static binary from the "
                 "AutoDock Vina releases (the PyPI package needs compilation "
                 "and usually fails), or pass --vina /path/to/vina.\n"
                 "On Apple Silicon use a native arm64 build if one is "
                 "available; Rosetta works but is slower.")
    try:
        out = subprocess.run([exe, "--version"], capture_output=True, text=True,
                             timeout=20)
        ver = out.stdout.strip().splitlines()[0] if out.stdout.strip() else "unknown"
    except Exception as exc:                                    # noqa: BLE001
        sys.exit(f"could not run {exe}: {exc}")
    return exe, ver


# ------------------------------------------------------------------ one dock
def priority_kwargs(niceness: int) -> dict:
    """Run a worker at reduced priority, on whichever OS this is.

    POSIX gets `os.nice`. **Windows has no `os.nice` and does not support
    `preexec_fn` at all**, so an earlier version of this silently ran every
    worker at normal priority there - the machine would have been unusable
    during a screen, which is the one thing `--nice` exists to prevent. Windows
    instead takes a priority *class* at creation time, so the nice value is
    mapped onto one.
    """
    if niceness <= 0:
        return {}
    if hasattr(os, "nice"):                     # Linux, macOS
        return {"preexec_fn": lambda: os.nice(niceness)}        # noqa: PLW1509
    below = getattr(subprocess, "BELOW_NORMAL_PRIORITY_CLASS", None)
    idle = getattr(subprocess, "IDLE_PRIORITY_CLASS", None)
    if below is None or idle is None:           # not Windows either: give up
        return {}
    return {"creationflags": idle if niceness >= 15 else below}


def priority_description(niceness: int) -> str:
    if niceness <= 0:
        return "normal priority"
    if hasattr(os, "nice"):
        return f"nice +{niceness}"
    if getattr(subprocess, "BELOW_NORMAL_PRIORITY_CLASS", None) is None:
        return "normal priority (this OS offers no way to lower it)"
    return ("Windows IDLE priority class" if niceness >= 15
            else "Windows BELOW_NORMAL priority class")


def dock_one(exe: str, receptor: Path, box: Path, lig: Path, out: Path,
             exhaustiveness: int, niceness: int) -> dict:
    cid = lig.stem
    if _stop.is_set():
        return {"catalog_id": cid, "status": "skipped_stopping"}
    cmd = [exe, "--receptor", str(receptor), "--ligand", str(lig),
           "--config", str(box), "--exhaustiveness", str(exhaustiveness),
           "--num_modes", str(NUM_MODES), "--energy_range", str(ENERGY_RANGE),
           "--seed", str(SEED), "--cpu", "1", "--out", str(out)]
    kw = priority_kwargs(niceness)
    t0 = time.time()
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, **kw)
    except Exception as exc:                                    # noqa: BLE001
        return {"catalog_id": cid, "status": f"launch_failed: {exc}"[:150],
                "seconds": round(time.time() - t0, 1)}
    dt = round(time.time() - t0, 1)
    if proc.returncode != 0:
        err = (proc.stderr or proc.stdout or "").strip().splitlines()
        return {"catalog_id": cid, "seconds": dt,
                "status": f"vina_failed: {err[-1] if err else proc.returncode}"[:150]}
    if not out.exists():
        return {"catalog_id": cid, "seconds": dt, "status": "no_output_written"}
    scores = [float(l.split()[3]) for l in out.read_text().splitlines()
              if l.startswith("REMARK VINA RESULT")]
    if not scores:
        return {"catalog_id": cid, "seconds": dt, "status": "no_poses"}
    return {"catalog_id": cid, "best_score": scores[0], "n_modes": len(scores),
            "scores": " ".join(f"{s:.3f}" for s in scores), "seconds": dt,
            "status": "ok"}


# ------------------------------------------------------------------ resume
def already_done(csv_path: Path) -> set[str]:
    if not csv_path.exists():
        return set()
    done = set()
    with csv_path.open(newline="") as fh:
        for row in csv.DictReader(fh):
            # a failed ligand is retried on the next run; only successes stick
            if row.get("status") == "ok":
                done.add(row["catalog_id"])
    return done


def check_version_match(csv_path: Path, ver: str) -> None:
    """Refuse to mix Vina versions into one results file."""
    meta = csv_path.with_suffix(".meta")
    if meta.exists():
        prev = meta.read_text().strip()
        if prev != ver:
            sys.exit(f"This results file was started with '{prev}' but this "
                     f"machine has '{ver}'.\nVina's seed is only reproducible "
                     f"for a fixed binary version, so mixing them would make "
                     f"the\nscreen unreproducible. Use the same version, or "
                     f"start a fresh --out file.")
    else:
        meta.parent.mkdir(parents=True, exist_ok=True)
        meta.write_text(ver + "\n")


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(
        description="Virtual screen one target against its prepared ligand set.")
    ap.add_argument("--target", default="TSSK6")
    ap.add_argument("--jobs", type=int, default=0,
                    help="parallel ligands; default = usable cores minus --reserve")
    ap.add_argument("--reserve", type=int, default=2,
                    help="cores to leave free so the machine stays usable "
                         "(default 2)")
    ap.add_argument("--nice", type=int, default=10,
                    help="niceness for every worker, 0-19 (default 10)")
    ap.add_argument("--exhaustiveness", type=int, default=EXHAUSTIVENESS)
    ap.add_argument("--box", default=None,
                    help="box file (default <TARGET>_p8.box.txt, the screen box)")
    ap.add_argument("--ligands", default=None,
                    help="directory of ligand PDBQTs (default the target's set)")
    ap.add_argument("--out", default=None, help="results CSV")
    ap.add_argument("--vina", default=None, help="path to the vina binary")
    ap.add_argument("--limit", type=int, default=0,
                    help="dock only N ligands - a smoke test on a new machine")
    ap.add_argument("--dry-run", action="store_true",
                    help="print the plan and the exact vina command, run nothing")
    args = ap.parse_args()

    t = args.target
    receptor = PREPARED / f"{t}.pdbqt"
    box = Path(args.box) if args.box else PREPARED / f"{t}_p8.box.txt"
    ligdir = Path(args.ligands) if args.ligands else LIGANDS / t
    out_csv = Path(args.out) if args.out else RESULTS / f"screen_{t}.csv"
    posedir = RESULTS / f"screen_{t}_poses"

    missing = [str(p.relative_to(ROOT)) if p.is_relative_to(ROOT) else str(p)
               for p in (receptor, box, ligdir) if not p.exists()]
    if missing:
        sys.exit("missing input(s): " + ", ".join(missing) +
                 "\n\nThese are gitignored, so a fresh clone does not have them."
                 "\nBuild the transfer archive on the machine that does:"
                 "\n    uv run python scripts/pack_screen_inputs.py --target "
                 f"{t}\nthen unpack it at the repo root here.")

    exe, ver = vina_binary(args.vina)
    cores, how = detect_cores()
    jobs = args.jobs or max(1, cores - args.reserve)
    ligands = sorted(ligdir.glob("*.pdbqt"))
    if not ligands:
        sys.exit(f"no ligand PDBQTs in {ligdir}")

    check_version_match(out_csv, ver)
    done = already_done(out_csv)
    todo = [l for l in ligands if l.stem not in done]
    if args.limit:
        todo = todo[:args.limit]

    print(f"target          {t}")
    print(f"receptor        {receptor.name}")
    print(f"box             {box.name}")
    print(f"ligands         {len(ligands):,} total, {len(done):,} already done, "
          f"{len(todo):,} to do")
    print(f"vina            {ver}  ({exe})")
    print(f"cores           {how}")
    print(f"parallel        {jobs} ligands at once, {args.reserve} core(s) left "
          f"free, {priority_description(args.nice)}")
    print(f"params          exhaustiveness {args.exhaustiveness}, "
          f"num_modes {NUM_MODES}, seed {SEED}, --cpu 1 per ligand")
    print(f"results         {out_csv.relative_to(ROOT)}  (appended, resumable)")
    print(f"poses           {posedir.relative_to(ROOT)}")

    if args.dry_run or not todo:
        if todo:
            example = todo[0]
            print("\nexact command per ligand:\n  " + " ".join(
                [exe, "--receptor", str(receptor), "--ligand", str(example),
                 "--config", str(box), "--exhaustiveness",
                 str(args.exhaustiveness), "--num_modes", str(NUM_MODES),
                 "--energy_range", str(ENERGY_RANGE), "--seed", str(SEED),
                 "--cpu", "1", "--out", str(posedir / example.name)]))
        else:
            print("\nnothing to do - every ligand already has a result.")
        return

    posedir.mkdir(parents=True, exist_ok=True)
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    new_file = not out_csv.exists()

    def on_signal(signum, _frame):
        if not _stop.is_set():
            _stop.set()
            print(f"\n[{signal.Signals(signum).name}] finishing the ligands in "
                  f"flight, then stopping. Re-run the same command to resume.",
                  flush=True)
    for sig in (signal.SIGINT, signal.SIGTERM):
        signal.signal(sig, on_signal)

    t0 = time.time()
    n_ok = n_fail = 0
    lock = threading.Lock()
    with out_csv.open("a", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=FIELDS, extrasaction="ignore")
        if new_file:
            writer.writeheader()
            fh.flush()
        print(f"\nstarting {len(todo):,} docking runs\n", flush=True)
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            futures = [pool.submit(dock_one, exe, receptor, box, lig,
                                   posedir / lig.name, args.exhaustiveness,
                                   args.nice) for lig in todo]
            for i, fut in enumerate(futures, start=1):
                row = fut.result()
                with lock:
                    writer.writerow(row)
                    fh.flush()
                    if row.get("status") == "ok":
                        n_ok += 1
                    elif row.get("status") != "skipped_stopping":
                        n_fail += 1
                        print(f"  FAIL {row['catalog_id']}: {row['status']}",
                              flush=True)
                    if i % 50 == 0 or i == len(futures):
                        el = time.time() - t0
                        rate = i / el if el else 0
                        left = (len(futures) - i) / rate if rate else 0
                        print(f"  {i:,}/{len(futures):,}  "
                              f"{rate * 3600:.0f} ligands/h  "
                              f"elapsed {el / 3600:.1f} h  "
                              f"eta {left / 3600:.1f} h", flush=True)

    el = time.time() - t0
    print(f"\ndocked {n_ok:,} ok, {n_fail:,} failed, in {el / 3600:.2f} h")
    if n_ok:
        print(f"throughput {n_ok / el * 3600:.0f} ligands/h on {jobs} workers "
              f"({el / n_ok:.1f} s per ligand)")
    remaining = len(ligands) - len(already_done(out_csv))
    if remaining:
        print(f"{remaining:,} ligands still to do - re-run the same command to "
              f"resume.")
    else:
        print("screen complete. Rank with the caveat from the CDK2 control: "
              "Vina's score\nalone is not a reliable ordering - re-dock the top "
              "hits at higher exhaustiveness.")


if __name__ == "__main__":
    main()
