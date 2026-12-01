#!/usr/bin/env python3
"""Zero-dependency Linux /proc Peak-RSS benchmark orchestrator (Experiments 1-5)."""

import csv
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(line_buffering=True)

CODE_DIR = Path(__file__).resolve().parent
ROOT_DIR = CODE_DIR.parent
RES_DIR = ROOT_DIR / "results"
RES_DIR.mkdir(parents=True, exist_ok=True)
RSCRIPT = shutil.which("Rscript") or "Rscript"


def get_system_ram_gb() -> float:
    try:
        with open("/proc/meminfo", "r", encoding="utf-8") as f:
            for line in f:
                if line.startswith("MemTotal:"):
                    kb = int(line.split()[1])
                    return kb / (1024.0 * 1024.0)
    except OSError:
        pass
    return 16.0


def read_proc_tree_rss_kb(root_pid: int) -> tuple[int, int]:
    """Return (sum_current_VmRSS_kb, max_or_sum_VmHWM_kb) across root_pid + all descendants."""
    children_map: dict[int, list[int]] = {}
    rss_map: dict[int, int] = {}
    hwm_map: dict[int, int] = {}

    for entry in os.listdir("/proc"):
        if not entry.isdigit():
            continue
        pid = int(entry)
        try:
            with open(f"/proc/{pid}/status", "r", encoding="utf-8", errors="ignore") as f:
                ppid = None
                vm_rss = 0
                vm_hwm = 0
                for line in f:
                    if line.startswith("PPid:"):
                        ppid = int(line.split()[1])
                    elif line.startswith("VmRSS:"):
                        vm_rss = int(line.split()[1])
                    elif line.startswith("VmHWM:"):
                        vm_hwm = int(line.split()[1])
                if ppid is not None:
                    children_map.setdefault(ppid, []).append(pid)
                    rss_map[pid] = vm_rss
                    hwm_map[pid] = vm_hwm
        except OSError:
            continue

    if root_pid not in rss_map:
        return 0, 0

    # BFS over process tree
    queue = [root_pid]
    seen = set()
    sum_rss = 0
    sum_hwm = 0
    while queue:
        cur = queue.pop(0)
        if cur in seen:
            continue
        seen.add(cur)
        sum_rss += rss_map.get(cur, 0)
        sum_hwm += hwm_map.get(cur, 0)
        queue.extend(children_map.get(cur, []))
    return sum_rss, sum_hwm


def run_monitored_r(cmd: list[str], timeout_sec: int = 3600) -> dict:
    t0 = time.perf_counter()
    proc = subprocess.Popen(
        cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        cwd=str(CODE_DIR),
    )
    peak_rss_kb = 0
    peak_hwm_kb = 0
    while proc.poll() is None:
        cur_rss, cur_hwm = read_proc_tree_rss_kb(proc.pid)
        if cur_rss > peak_rss_kb:
            peak_rss_kb = cur_rss
        if cur_hwm > peak_hwm_kb:
            peak_hwm_kb = cur_hwm
        if (time.perf_counter() - t0) > timeout_sec:
            proc.kill()
            raise TimeoutError(f"Timed out after {timeout_sec}s: {cmd}")
        time.sleep(0.04)

    stdout, stderr = proc.communicate()
    wall_sec = time.perf_counter() - t0
    peak_mib = max(peak_rss_kb, peak_hwm_kb) / 1024.0
    return {
        "returncode": proc.returncode,
        "wall_sec": wall_sec,
        "peak_rss_mib": peak_mib,
        "stdout": stdout,
        "stderr": stderr,
    }


def parse_kv_line(stdout: str, prefix: str) -> dict:
    for line in stdout.splitlines():
        if line.startswith(prefix):
            out = {}
            for p in line.strip().split("|")[1:]:
                if "=" in p:
                    k, v = p.split("=", 1)
                    out[k] = v
            return out
    return {}


def analytical_full_matrix_gb(n_i: int, n_t: int) -> float:
    return (2 * n_i * (n_t + 1) * 28) / (1024**3)


def precompile_rcpp():
    print("[0] Pre-compiling microsim_rcpp.cpp into rcpp_cache...")
    pre = CODE_DIR / "_precompile.R"
    pre.write_text(
        f'Rcpp::sourceCpp("{ (CODE_DIR / "microsim_rcpp.cpp").as_posix() }", '
        f'cacheDir = "{ (CODE_DIR / "rcpp_cache").as_posix() }")\n'
        'cat("PRECOMPILE_OK\\n")\n',
        encoding="utf-8",
    )
    res = subprocess.run([RSCRIPT, str(pre)], capture_output=True, text=True)
    if res.returncode != 0 or "PRECOMPILE_OK" not in res.stdout:
        raise RuntimeError(f"Rcpp precompile failed:\n{res.stdout}\n{res.stderr}")
    print("    Rcpp precompiled cleanly.")


def run_exp1():
    print("[1] Running Experiment 1: Numerical Verification...")
    r = run_monitored_r([RSCRIPT, str(CODE_DIR / "worker_exp1.R")])
    if r["returncode"] != 0:
        raise RuntimeError(f"Exp 1 failed:\n{r['stdout']}\n{r['stderr']}")
    print(r["stdout"].strip())


def run_exp2(safe_ram_gb: float):
    print(f"[2] Running Experiment 2: Cohort & Horizon Scaling (safe full-matrix cap = {safe_ram_gb:.1f} GB)...")
    ni_grid = [1000, 5000, 10000, 25000, 50000, 100000, 250000, 500000, 1000000]
    archs = ["R_vec_full", "R_vec_time_step", "R_stream_batched", "Rcpp_full", "Rcpp_stream"]
    rows_ni = []

    for arch in archs:
        for n_i in ni_grid:
            raw_gb = analytical_full_matrix_gb(n_i, 360) if arch.endswith("_full") else 0.0
            est_gb = raw_gb * (2.6 if arch == "R_vec_full" else 1.25)
            if arch.endswith("_full") and est_gb > safe_ram_gb:
                print(f"    SKIP {arch} n_i={n_i}: est {est_gb:.2f} GB > {safe_ram_gb:.1f} GB")
                rows_ni.append({
                    "architecture": arch, "n_i": n_i, "n_t": 360, "batch_size": 0, "rep": 0,
                    "status": "EXCEEDS_SAFE_RAM", "analytical_raw_gb": round(raw_gb, 4),
                    "peak_rss_mib": "", "sim_sec": "", "wall_sec": ""
                })
                continue

            if arch.startswith("Rcpp_"):
                n_reps = 3 if n_i <= 500000 else 2
            elif arch == "R_vec_full":
                n_reps = 3 if n_i <= 50000 else 1
            else:
                n_reps = 3 if n_i <= 50000 else 1

            b_arg = 5000 if arch == "R_stream_batched" else 0
            for rep in range(1, n_reps + 1):
                r = run_monitored_r([
                    RSCRIPT, str(CODE_DIR / "worker_single.R"),
                    arch, str(n_i), "360", str(b_arg if b_arg else 1), "TRUE"
                ])
                if r["returncode"] != 0:
                    print(f"    OOM/ERR {arch} n_i={n_i}: {r['stderr'][:200]}")
                    rows_ni.append({
                        "architecture": arch, "n_i": n_i, "n_t": 360, "batch_size": b_arg, "rep": rep,
                        "status": "OOM_OR_ERROR", "analytical_raw_gb": round(raw_gb, 4),
                        "peak_rss_mib": round(r["peak_rss_mib"], 2), "sim_sec": "", "wall_sec": round(r["wall_sec"], 3)
                    })
                    break
                kv = parse_kv_line(r["stdout"], "RESULT|")
                sim_sec = float(kv["sim_sec"])
                print(f"    {arch:18s} n_i={n_i:7d} rep={rep}: PeakRSS={r['peak_rss_mib']:7.1f} MiB, sim={sim_sec:6.3f}s")
                rows_ni.append({
                    "architecture": arch, "n_i": n_i, "n_t": 360, "batch_size": b_arg, "rep": rep,
                    "status": "OK", "analytical_raw_gb": round(raw_gb, 4),
                    "peak_rss_mib": round(r["peak_rss_mib"], 2), "sim_sec": round(sim_sec, 6),
                    "wall_sec": round(r["wall_sec"], 3)
                })

    with open(RES_DIR / "exp2_scaling_ni.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows_ni[0].keys()))
        w.writeheader()
        w.writerows(rows_ni)

    nt_grid = [30, 120, 360, 600]
    rows_nt = []
    for arch in archs:
        for n_t in nt_grid:
            raw_gb = analytical_full_matrix_gb(100000, n_t) if arch.endswith("_full") else 0.0
            est_gb = raw_gb * (2.6 if arch == "R_vec_full" else 1.25)
            if arch.endswith("_full") and est_gb > safe_ram_gb:
                print(f"    SKIP {arch} n_t={n_t}: est {est_gb:.2f} GB > {safe_ram_gb:.1f} GB")
                rows_nt.append({
                    "architecture": arch, "n_i": 100000, "n_t": n_t, "batch_size": 0, "rep": 0,
                    "status": "EXCEEDS_SAFE_RAM", "analytical_raw_gb": round(raw_gb, 4),
                    "peak_rss_mib": "", "sim_sec": "", "wall_sec": ""
                })
                continue
            b_arg = 5000 if arch == "R_stream_batched" else 0
            n_reps = 3 if arch.startswith("Rcpp_") else 1
            for rep in range(1, n_reps + 1):
                r = run_monitored_r([
                    RSCRIPT, str(CODE_DIR / "worker_single.R"),
                    arch, "100000", str(n_t), str(b_arg if b_arg else 1), "TRUE"
                ])
                if r["returncode"] != 0:
                    rows_nt.append({
                        "architecture": arch, "n_i": 100000, "n_t": n_t, "batch_size": b_arg, "rep": rep,
                        "status": "OOM_OR_ERROR", "analytical_raw_gb": round(raw_gb, 4),
                        "peak_rss_mib": round(r["peak_rss_mib"], 2), "sim_sec": "", "wall_sec": round(r["wall_sec"], 3)
                    })
                    break
                kv = parse_kv_line(r["stdout"], "RESULT|")
                sim_sec = float(kv["sim_sec"])
                print(f"    {arch:18s} n_t={n_t:3d} (100k) rep={rep}: PeakRSS={r['peak_rss_mib']:7.1f} MiB, sim={sim_sec:6.3f}s")
                rows_nt.append({
                    "architecture": arch, "n_i": 100000, "n_t": n_t, "batch_size": b_arg, "rep": rep,
                    "status": "OK", "analytical_raw_gb": round(raw_gb, 4),
                    "peak_rss_mib": round(r["peak_rss_mib"], 2), "sim_sec": round(sim_sec, 6),
                    "wall_sec": round(r["wall_sec"], 3)
                })

    with open(RES_DIR / "exp2_scaling_nt.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows_nt[0].keys()))
        w.writeheader()
        w.writerows(rows_nt)


def run_exp3() -> int:
    print("[3] Running Experiment 3: Batch Size (B) Tuning at n_i = 100,000, n_t = 360...")
    b_grid = [250, 500, 1000, 2500, 5000, 10000, 25000, 50000, 100000]
    rows = []
    mean_times = {}
    for B in b_grid:
        times = []
        for rep in range(1, 3):
            r = run_monitored_r([
                RSCRIPT, str(CODE_DIR / "worker_single.R"),
                "R_stream_batched", "100000", "360", str(B), "TRUE"
            ])
            kv = parse_kv_line(r["stdout"], "RESULT|")
            sim_sec = float(kv["sim_sec"])
            times.append(sim_sec)
            print(f"    B={B:6d} rep={rep}: PeakRSS={r['peak_rss_mib']:6.1f} MiB, sim={sim_sec:6.3f}s")
            rows.append({
                "batch_size": B, "n_i": 100000, "n_t": 360, "rep": rep,
                "peak_rss_mib": round(r["peak_rss_mib"], 2),
                "sim_sec": round(sim_sec, 6), "wall_sec": round(r["wall_sec"], 3)
            })
        mean_times[B] = sum(times) / len(times)

    with open(RES_DIR / "exp3_batch_tuning.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    best_B = min(mean_times, key=mean_times.get)
    print(f"    Optimal B* = {best_B} (mean sim = {mean_times[best_B]:.3f}s)")
    return best_B


def run_exp4(best_B: int, total_ram_gb: float):
    n_cores = os.cpu_count() or 8
    workers_grid = [w for w in [1, 2, 4, 8, 16] if w <= n_cores]
    n_psa = 16 if n_cores >= 8 else 8
    n_i = 100000
    print(f"[4] Running Experiment 4: Parallel PSA Memory Wall ({n_psa} PSA draws, n_i={n_i}, workers={workers_grid}, B*={best_B})...")
    archs = ["R_vec_full", "R_vec_time_step", "R_stream_batched", "Rcpp_stream"]
    out_csv = RES_DIR / "exp4_parallel_psa.csv"
    fieldnames = ["architecture", "workers", "n_psa", "n_i", "n_t", "batch_size", "status", "projected_gb", "agg_peak_rss_mib", "psa_sec", "wall_sec"]
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        csv.DictWriter(f, fieldnames=fieldnames).writeheader()

    single_rss = None
    for arch in archs:
        for P in workers_grid:
            if arch == "R_vec_full" and P > 1 and single_rss is not None and (single_rss * P / 1024.0) > (0.65 * total_ram_gb):
                est_gb = (single_rss * P) / 1024.0
                print(f"    SKIP {arch} P={P}: projected aggregate {est_gb:.2f} GB > {0.65*total_ram_gb:.1f} GB")
                with open(out_csv, "a", newline="", encoding="utf-8") as f:
                    csv.DictWriter(f, fieldnames=fieldnames).writerow({
                        "architecture": arch, "workers": P, "n_psa": n_psa, "n_i": n_i, "n_t": 360,
                        "batch_size": 0, "status": "EXCEEDS_WORKSTATION_RAM", "projected_gb": round(est_gb, 2),
                        "agg_peak_rss_mib": "", "psa_sec": "", "wall_sec": ""
                    })
                continue

            b_arg = best_B if arch == "R_stream_batched" else 1
            r = run_monitored_r([
                RSCRIPT, str(CODE_DIR / "worker_parallel_psa.R"),
                arch, str(P), str(n_psa), str(n_i), "360", str(b_arg)
            ])
            if r["returncode"] != 0:
                print(f"    ERROR {arch} P={P}: {r['stderr'][:250]}")
                with open(out_csv, "a", newline="", encoding="utf-8") as f:
                    csv.DictWriter(f, fieldnames=fieldnames).writerow({
                        "architecture": arch, "workers": P, "n_psa": n_psa, "n_i": n_i, "n_t": 360,
                        "batch_size": best_B if arch == "R_stream_batched" else 0,
                        "status": "OOM_OR_ERROR", "projected_gb": "",
                        "agg_peak_rss_mib": round(r["peak_rss_mib"], 2), "psa_sec": "", "wall_sec": round(r["wall_sec"], 3)
                    })
                continue
            kv = parse_kv_line(r["stdout"], "PSA_RESULT|")
            psa_sec = float(kv["psa_sec"])
            agg_hwm_str = kv.get("agg_hwm_mib", "NA")
            try:
                agg_hwm_mib = float(agg_hwm_str)
            except ValueError:
                agg_hwm_mib = 0.0
            agg_peak_mib = max(r["peak_rss_mib"], agg_hwm_mib)
            if arch == "R_vec_full" and P == 1:
                single_rss = agg_peak_mib
            print(f"    {arch:18s} P={P:2d}: AggPeakRSS={agg_peak_mib:8.1f} MiB, psa_sec={psa_sec:7.2f}s")
            with open(out_csv, "a", newline="", encoding="utf-8") as f:
                csv.DictWriter(f, fieldnames=fieldnames).writerow({
                    "architecture": arch, "workers": P, "n_psa": n_psa, "n_i": n_i, "n_t": 360,
                    "batch_size": best_B if arch == "R_stream_batched" else 0,
                    "status": "OK", "projected_gb": "",
                    "agg_peak_rss_mib": round(agg_peak_mib, 2),
                    "psa_sec": round(psa_sec, 4), "wall_sec": round(r["wall_sec"], 3)
                })


def run_exp5():
    print("[5] Running Experiment 5: 1,000-PSA EVPI Bias & Adaptive Online MCSE Stopping...")
    r = run_monitored_r([RSCRIPT, str(CODE_DIR / "run_exp5_evpi.R")], timeout_sec=7200)
    if r["returncode"] != 0:
        raise RuntimeError(f"Exp 5 failed:\n{r['stdout']}\n{r['stderr']}")
    print(f"    Exp 5 Aggregate Peak RSS: {r['peak_rss_mib']:.1f} MiB, wall={r['wall_sec']:.1f}s")
    print(r["stdout"])


if __name__ == "__main__":
    t_all = time.perf_counter()
    ram_gb = get_system_ram_gb()
    # Cap single-process full matrix test at 14 GB on large servers (or 0.5*RAM on smaller machines)
    safe_cap_gb = min(14.0, 0.55 * ram_gb)
    print(f"Detected System RAM: {ram_gb:.2f} GiB | Logical CPUs: {os.cpu_count()} | Safe Full-Matrix Cap: {safe_cap_gb:.2f} GiB")

    precompile_rcpp()
    if "--only-exp4-exp5" in sys.argv:
        best_B = 25000
        run_exp4(best_B, ram_gb)
        run_exp5()
    else:
        run_exp1()
        run_exp2(safe_cap_gb)
        best_B = run_exp3()
        run_exp4(best_B, ram_gb)
        run_exp5()
    print(f"\nALL KUDOS BENCHMARKS COMPLETED IN {(time.perf_counter() - t_all)/60.0:.2f} MINUTES.")
