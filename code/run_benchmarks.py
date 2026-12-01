#!/usr/bin/env python3
"""Zero-dependency Linux /proc PSS & VmHWM benchmark orchestrator (Experiments 0-5: baseline, 1M scaling, GC batch tuning, 16-worker PSA, EVPI/Stein)."""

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
PERF = shutil.which("perf")


def get_system_ram_gb() -> float:
    try:
        with open("/proc/meminfo", "r", encoding="utf-8") as f:
            for line in f:
                if line.startswith("MemTotal:"):
                    return int(line.split()[1]) / (1024.0 * 1024.0)
    except OSError:
        pass
    return 16.0


def read_proc_tree_mem_kb(root_pid: int) -> tuple[int, int, int]:
    """Return (sum_current_VmRSS_kb, sum_VmHWM_kb, sum_current_Pss_kb) across root_pid + all descendants."""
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
        return 0, 0, 0

    queue = [root_pid]
    seen = set()
    sum_rss = 0
    sum_hwm = 0
    sum_pss = 0
    while queue:
        cur = queue.pop(0)
        if cur in seen:
            continue
        seen.add(cur)
        sum_rss += rss_map.get(cur, 0)
        sum_hwm += hwm_map.get(cur, 0)
        try:
            with open(f"/proc/{cur}/smaps_rollup", "r", encoding="utf-8", errors="ignore") as sf:
                for sline in sf:
                    if sline.startswith("Pss:"):
                        sum_pss += int(sline.split()[1])
                        break
        except OSError:
            pass
        queue.extend(children_map.get(cur, []))
    return sum_rss, sum_hwm, sum_pss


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
    peak_sum_hwm_kb = 0
    peak_pss_kb = 0
    while proc.poll() is None:
        cur_rss, cur_hwm, cur_pss = read_proc_tree_mem_kb(proc.pid)
        if cur_rss > peak_rss_kb:
            peak_rss_kb = cur_rss
        if cur_hwm > peak_sum_hwm_kb:
            peak_sum_hwm_kb = cur_hwm
        if cur_pss > peak_pss_kb:
            peak_pss_kb = cur_pss
        if (time.perf_counter() - t0) > timeout_sec:
            proc.kill()
            raise TimeoutError(f"Timed out after {timeout_sec}s: {cmd}")
        time.sleep(0.04)

    stdout, stderr = proc.communicate()
    wall_sec = time.perf_counter() - t0
    return {
        "returncode": proc.returncode,
        "wall_sec": wall_sec,
        "peak_rss_mib": max(peak_rss_kb, peak_sum_hwm_kb) / 1024.0,
        "peak_tree_rss_mib": peak_rss_kb / 1024.0,
        "peak_sum_vmhwm_mib": peak_sum_hwm_kb / 1024.0,
        "peak_tree_pss_mib": (peak_pss_kb / 1024.0) if peak_pss_kb > 0 else (peak_rss_kb / 1024.0),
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


def run_exp0_baseline() -> dict[str, float]:
    print("[0b] Measuring baseline R / Rcpp process footprint...")
    rows = []
    baselines = {}
    for label, expr in [
        ("R_base", "Sys.sleep(0.15)"),
        ("R_with_Rcpp", f'Rcpp::sourceCpp("{(CODE_DIR / "microsim_rcpp.cpp").as_posix()}", cacheDir="{(CODE_DIR / "rcpp_cache").as_posix()}"); Sys.sleep(0.15)'),
    ]:
        pss_vals, rss_vals = [], []
        for rep in range(1, 4):
            r = run_monitored_r([RSCRIPT, "-e", expr])
            pss_vals.append(r["peak_tree_pss_mib"])
            rss_vals.append(r["peak_rss_mib"])
            rows.append({
                "process_type": label,
                "rep": rep,
                "peak_tree_pss_mib": round(r["peak_tree_pss_mib"], 2),
                "peak_rss_mib": round(r["peak_rss_mib"], 2),
            })
        baselines[label] = sum(pss_vals) / len(pss_vals)
        print(f"    {label:14s}: mean PSS={baselines[label]:6.2f} MiB, mean PeakRSS={sum(rss_vals)/len(rss_vals):6.2f} MiB")

    with open(RES_DIR / "exp0_baseline_ram.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    return baselines


def run_exp1():
    print("[1] Running Experiment 1: Numerical Verification & RNG Audit...")
    r = run_monitored_r([RSCRIPT, str(CODE_DIR / "worker_exp1.R")])
    if r["returncode"] != 0:
        raise RuntimeError(f"Exp 1 failed:\n{r['stdout']}\n{r['stderr']}")
    print(r["stdout"].strip())


def run_exp2(safe_ram_gb: float, baselines: dict[str, float]):
    print(f"[2] Running Experiment 2: Full Cohort & Horizon Scaling (safe cap = {safe_ram_gb:.1f} GB)...")
    ni_grid = [1000, 5000, 10000, 25000, 50000, 100000, 250000, 500000, 1000000]
    archs = ["R_vec_full", "R_vec_time_step", "R_stream_batched", "Rcpp_full", "Rcpp_stream"]
    rows_ni = []

    for arch in archs:
        base_mib = baselines["R_with_Rcpp"] if arch.startswith("Rcpp_") else baselines["R_base"]
        for n_i in ni_grid:
            raw_gb = analytical_full_matrix_gb(n_i, 360) if arch.endswith("_full") else 0.0
            est_gb = raw_gb * (2.6 if arch == "R_vec_full" else 1.25)
            if arch.endswith("_full") and est_gb > safe_ram_gb:
                print(f"    SKIP {arch} n_i={n_i}: est {est_gb:.2f} GB > {safe_ram_gb:.1f} GB")
                rows_ni.append({
                    "architecture": arch, "n_i": n_i, "n_t": 360, "batch_size": 0, "rep": 0,
                    "status": "EXCEEDS_SAFE_RAM", "analytical_raw_gb": round(raw_gb, 4),
                    "peak_rss_mib": "", "peak_tree_pss_mib": "", "delta_pss_mib": "",
                    "vcells_max_mb": "", "gc_sec": "", "sim_sec": "", "wall_sec": ""
                })
                continue

            if arch.startswith("Rcpp_"):
                n_reps = 3 if n_i <= 500000 else 2
            elif n_i <= 50000:
                n_reps = 3
            elif n_i <= 250000:
                n_reps = 2
            else:
                n_reps = 1

            b_arg = 25000 if arch == "R_stream_batched" else 0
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
                        "peak_rss_mib": round(r["peak_rss_mib"], 2),
                        "peak_tree_pss_mib": round(r["peak_tree_pss_mib"], 2),
                        "delta_pss_mib": round(max(0.0, r["peak_tree_pss_mib"] - base_mib), 2),
                        "vcells_max_mb": "", "gc_sec": "", "sim_sec": "", "wall_sec": round(r["wall_sec"], 3)
                    })
                    break
                kv = parse_kv_line(r["stdout"], "RESULT|")
                sim_sec = float(kv["sim_sec"])
                delta_pss = max(0.0, r["peak_tree_pss_mib"] - base_mib)
                print(f"    {arch:18s} n_i={n_i:7d} rep={rep}: PSS={r['peak_tree_pss_mib']:8.1f} MiB (delta={delta_pss:8.1f}), RSS={r['peak_rss_mib']:8.1f}, sim={sim_sec:7.3f}s")
                rows_ni.append({
                    "architecture": arch, "n_i": n_i, "n_t": 360, "batch_size": b_arg, "rep": rep,
                    "status": "OK", "analytical_raw_gb": round(raw_gb, 4),
                    "peak_rss_mib": round(r["peak_rss_mib"], 2),
                    "peak_tree_pss_mib": round(r["peak_tree_pss_mib"], 2),
                    "delta_pss_mib": round(delta_pss, 2),
                    "vcells_max_mb": kv.get("vcells_max_mb", ""),
                    "gc_sec": kv.get("gc_sec", ""),
                    "sim_sec": round(sim_sec, 6), "wall_sec": round(r["wall_sec"], 3)
                })

    with open(RES_DIR / "exp2_scaling_ni.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows_ni[0].keys()))
        w.writeheader()
        w.writerows(rows_ni)

    nt_grid = [30, 120, 360, 600]
    rows_nt = []
    for arch in archs:
        base_mib = baselines["R_with_Rcpp"] if arch.startswith("Rcpp_") else baselines["R_base"]
        for n_t in nt_grid:
            raw_gb = analytical_full_matrix_gb(100000, n_t) if arch.endswith("_full") else 0.0
            b_arg = 25000 if arch == "R_stream_batched" else 0
            n_reps = 3 if arch.startswith("Rcpp_") else 2
            for rep in range(1, n_reps + 1):
                r = run_monitored_r([
                    RSCRIPT, str(CODE_DIR / "worker_single.R"),
                    arch, "100000", str(n_t), str(b_arg if b_arg else 1), "TRUE"
                ])
                if r["returncode"] != 0:
                    rows_nt.append({
                        "architecture": arch, "n_i": 100000, "n_t": n_t, "batch_size": b_arg, "rep": rep,
                        "status": "OOM_OR_ERROR", "analytical_raw_gb": round(raw_gb, 4),
                        "peak_rss_mib": round(r["peak_rss_mib"], 2),
                        "peak_tree_pss_mib": round(r["peak_tree_pss_mib"], 2),
                        "delta_pss_mib": round(max(0.0, r["peak_tree_pss_mib"] - base_mib), 2),
                        "sim_sec": "", "wall_sec": round(r["wall_sec"], 3)
                    })
                    break
                kv = parse_kv_line(r["stdout"], "RESULT|")
                sim_sec = float(kv["sim_sec"])
                delta_pss = max(0.0, r["peak_tree_pss_mib"] - base_mib)
                print(f"    {arch:18s} n_t={n_t:3d} (100k) rep={rep}: PSS={r['peak_tree_pss_mib']:7.1f} MiB, sim={sim_sec:6.3f}s")
                rows_nt.append({
                    "architecture": arch, "n_i": 100000, "n_t": n_t, "batch_size": b_arg, "rep": rep,
                    "status": "OK", "analytical_raw_gb": round(raw_gb, 4),
                    "peak_rss_mib": round(r["peak_rss_mib"], 2),
                    "peak_tree_pss_mib": round(r["peak_tree_pss_mib"], 2),
                    "delta_pss_mib": round(delta_pss, 2),
                    "sim_sec": round(sim_sec, 6), "wall_sec": round(r["wall_sec"], 3)
                })

    with open(RES_DIR / "exp2_scaling_nt.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows_nt[0].keys()))
        w.writeheader()
        w.writerows(rows_nt)


def probe_perf_cache(B: int) -> dict[str, str]:
    if not PERF:
        return {"perf_status": "UNAVAILABLE", "cache_misses": "", "llc_load_misses": "", "l1d_load_misses": ""}
    cmd = [
        PERF, "stat", "-x", ",", "-e", "cache-misses,LLC-load-misses,L1-dcache-load-misses",
        RSCRIPT, str(CODE_DIR / "worker_single.R"), "R_stream_batched", "100000", "360", str(B), "TRUE"
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, cwd=str(CODE_DIR))
    if res.returncode != 0:
        return {"perf_status": "RESTRICTED", "cache_misses": "", "llc_load_misses": "", "l1d_load_misses": ""}
    metrics = {"perf_status": "OK", "cache_misses": "", "llc_load_misses": "", "l1d_load_misses": ""}
    for line in res.stderr.splitlines():
        parts = [p.strip() for p in line.split(",")]
        if len(parts) >= 3 and parts[0].isdigit():
            ev = parts[2].lower()
            if ev.startswith("cache-misses"):
                metrics["cache_misses"] = parts[0]
            elif ev.startswith("llc-load-misses"):
                metrics["llc_load_misses"] = parts[0]
            elif ev.startswith("l1-dcache-load-misses"):
                metrics["l1d_load_misses"] = parts[0]
    return metrics


def run_exp3(baselines: dict[str, float]) -> int:
    print("[3] Running Experiment 3: Batch Size (B) Tuning (5 replicates + GC/perf instrumentation)...")
    b_grid = [250, 500, 1000, 2500, 5000, 10000, 25000, 50000, 100000]
    rows = []
    perf_rows = []
    mean_times = {}
    base_mib = baselines["R_base"]
    for B in b_grid:
        times = []
        for rep in range(1, 6):
            r = run_monitored_r([
                RSCRIPT, str(CODE_DIR / "worker_single.R"),
                "R_stream_batched", "100000", "360", str(B), "TRUE"
            ])
            kv = parse_kv_line(r["stdout"], "RESULT|")
            sim_sec = float(kv["sim_sec"])
            delta_pss = max(0.0, r["peak_tree_pss_mib"] - base_mib)
            times.append(sim_sec)
            print(f"    B={B:6d} rep={rep}: PSS={r['peak_tree_pss_mib']:6.1f} MiB, sim={sim_sec:6.3f}s, gc={kv.get('gc_sec','?')}s, Vcells={kv.get('vcells_max_mb','?')}MB")
            rows.append({
                "batch_size": B, "n_i": 100000, "n_t": 360, "rep": rep,
                "peak_rss_mib": round(r["peak_rss_mib"], 2),
                "peak_tree_pss_mib": round(r["peak_tree_pss_mib"], 2),
                "delta_pss_mib": round(delta_pss, 2),
                "ncells_max_mb": kv.get("ncells_max_mb", ""),
                "vcells_max_mb": kv.get("vcells_max_mb", ""),
                "gc_sec": kv.get("gc_sec", ""),
                "sim_sec": round(sim_sec, 6), "wall_sec": round(r["wall_sec"], 3)
            })
        mean_times[B] = sum(times) / len(times)
        pm = probe_perf_cache(B)
        perf_rows.append({"batch_size": B, **pm})

    with open(RES_DIR / "exp3_batch_tuning.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    with open(RES_DIR / "exp3_perf_cache.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(perf_rows[0].keys()))
        w.writeheader()
        w.writerows(perf_rows)

    best_B = min(mean_times, key=mean_times.get)
    print(f"    Optimal B = {best_B} (mean sim = {mean_times[best_B]:.3f}s)")
    return best_B


def run_exp4(best_B: int, total_ram_gb: float):
    n_cores = os.cpu_count() or 8
    workers_grid = [w for w in [1, 2, 4, 8, 16] if w <= n_cores]
    n_psa = 16 if n_cores >= 8 else 8
    n_i = 100000
    print(f"[4] Running Experiment 4: Parallel PSA Memory Wall (all 5 archs, {n_psa} draws, n_i={n_i}, workers={workers_grid}, B={best_B})...")
    archs = ["R_vec_full", "R_vec_time_step", "R_stream_batched", "Rcpp_full", "Rcpp_stream"]
    out_csv = RES_DIR / "exp4_parallel_psa.csv"
    fieldnames = [
        "architecture", "workers", "rep", "n_psa", "n_i", "n_t", "batch_size", "status",
        "peak_tree_pss_mib", "peak_tree_rss_mib", "peak_sum_vmhwm_mib", "end_pss_mib", "agg_hwm_mib",
        "psa_sec", "wall_sec"
    ]
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        csv.DictWriter(f, fieldnames=fieldnames).writeheader()

    for arch in archs:
        for P in workers_grid:
            b_arg = best_B if arch == "R_stream_batched" else 1
            n_reps = 3 if (arch.startswith("Rcpp_") or P >= 4) else 1
            for rep in range(1, n_reps + 1):
                r = run_monitored_r([
                    RSCRIPT, str(CODE_DIR / "worker_parallel_psa.R"),
                    arch, str(P), str(n_psa), str(n_i), "360", str(b_arg)
                ])
                if r["returncode"] != 0:
                    print(f"    ERROR {arch} P={P} rep={rep}: {r['stderr'][:250]}")
                    with open(out_csv, "a", newline="", encoding="utf-8") as f:
                        csv.DictWriter(f, fieldnames=fieldnames).writerow({
                            "architecture": arch, "workers": P, "rep": rep, "n_psa": n_psa, "n_i": n_i, "n_t": 360,
                            "batch_size": best_B if arch == "R_stream_batched" else 0,
                            "status": "OOM_OR_ERROR",
                            "peak_tree_pss_mib": round(r["peak_tree_pss_mib"], 2),
                            "peak_tree_rss_mib": round(r["peak_tree_rss_mib"], 2),
                            "peak_sum_vmhwm_mib": round(r["peak_sum_vmhwm_mib"], 2),
                            "end_pss_mib": "", "agg_hwm_mib": "", "psa_sec": "", "wall_sec": round(r["wall_sec"], 3)
                        })
                    break
                kv = parse_kv_line(r["stdout"], "PSA_RESULT|")
                psa_sec = float(kv["psa_sec"])
                agg_hwm_mib = float(kv.get("agg_hwm_mib", "0") or 0)
                end_pss_mib = float(kv.get("end_pss_mib", "0") or 0)
                sum_hwm = max(r["peak_sum_vmhwm_mib"], agg_hwm_mib)
                print(
                    f"    {arch:18s} P={P:2d} rep={rep}: TreePSS={r['peak_tree_pss_mib']:8.1f} MiB, "
                    f"SumVmHWM={sum_hwm:8.1f} MiB, psa_sec={psa_sec:7.2f}s"
                )
                with open(out_csv, "a", newline="", encoding="utf-8") as f:
                    csv.DictWriter(f, fieldnames=fieldnames).writerow({
                        "architecture": arch, "workers": P, "rep": rep, "n_psa": n_psa, "n_i": n_i, "n_t": 360,
                        "batch_size": best_B if arch == "R_stream_batched" else 0,
                        "status": "OK",
                        "peak_tree_pss_mib": round(r["peak_tree_pss_mib"], 2),
                        "peak_tree_rss_mib": round(r["peak_tree_rss_mib"], 2),
                        "peak_sum_vmhwm_mib": round(sum_hwm, 2),
                        "end_pss_mib": round(end_pss_mib, 2),
                        "agg_hwm_mib": round(agg_hwm_mib, 2),
                        "psa_sec": round(psa_sec, 4), "wall_sec": round(r["wall_sec"], 3)
                    })


def run_exp5():
    print("[5] Running Experiment 5: 1,000-PSA EVPI Pareto Frontier & Two-Stage Stein...")
    r = run_monitored_r([RSCRIPT, str(CODE_DIR / "run_exp5_evpi.R")], timeout_sec=7200)
    if r["returncode"] != 0:
        raise RuntimeError(f"Exp 5 failed:\n{r['stdout']}\n{r['stderr']}")
    print(f"    Exp 5 Peak Tree PSS: {r['peak_tree_pss_mib']:.1f} MiB (SumVmHWM={r['peak_sum_vmhwm_mib']:.1f} MiB), wall={r['wall_sec']:.1f}s")
    print(r["stdout"])


if __name__ == "__main__":
    t_all = time.perf_counter()
    ram_gb = get_system_ram_gb()
    # Allow full 1M trajectory benchmarks without artificial 14 GiB cap on high-RAM servers
    safe_cap_gb = min(120.0, 0.40 * ram_gb)
    print(f"Detected System RAM: {ram_gb:.2f} GiB | Logical CPUs: {os.cpu_count()} | Safe Full-Matrix Cap: {safe_cap_gb:.2f} GiB")

    precompile_rcpp()
    baselines = run_exp0_baseline()
    run_exp1()
    run_exp2(safe_cap_gb, baselines)
    best_B = run_exp3(baselines)
    run_exp4(best_B, ram_gb)
    run_exp5()
    print(f"\nALL BENCHMARKS COMPLETED IN {(time.perf_counter() - t_all)/60.0:.2f} MINUTES.")
