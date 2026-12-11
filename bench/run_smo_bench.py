#!/usr/bin/env python3
import argparse
import os
import subprocess
import sys
import time

CSV_HEADER = (
    "name,impl,n,nnz_upper,threads,nrhs,analyze_ms,fact_ms,solve_ms,"
    "tot1_ms,amort5_ms,amort10_ms,factor_nnz,num_flops,n_sup,sup_height,"
    "max_sup_sz,perturb_pivots,singularities,ir_steps,rel_res,berr_inf,rss_mb,"
    "det_exact,repeats,ana_spread_ms,fct_spread_ms,slv_spread_ms"
)

def parse_matrix_list(path):
    items = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) >= 2:
                items.append((parts[0], parts[1]))
    return items

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True)
    ap.add_argument("--matrix_list", required=True)
    ap.add_argument("--so", default="native")
    ap.add_argument("--order", default="SCOTCH")
    ap.add_argument("--matching", type=int, default=1)
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--nrhs", type=int, default=1)
    ap.add_argument("--repeats", type=int, default=1)
    ap.add_argument("--fact_rounds", type=int, default=1)
    ap.add_argument("--solve_rounds", type=int, default=3)
    ap.add_argument("--iter_ref", type=int, default=2)
    ap.add_argument("--perturb_mag", type=int, default=12)
    ap.add_argument("--stable_order", type=int, default=1)
    ap.add_argument("--det_par", type=int, default=1)
    ap.add_argument("--det_check", type=int, default=0)
    ap.add_argument("--strict", type=int, default=0)
    ap.add_argument("--timeout", type=int, default=120)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    items = parse_matrix_list(args.matrix_list)
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(args.threads)

    with open(args.out, "w") as out_f:
        out_f.write(CSV_HEADER + "\n")
        out_f.flush()
        print(CSV_HEADER, flush=True)
        for name, mpath in items:
            cmd = [
                args.bin,
                "--matrix", mpath,
                "--name", name,
                "--so", args.so,
                "--order", args.order,
                "--matching", str(args.matching),
                "--threads", str(args.threads),
                "--nrhs", str(args.nrhs),
                "--repeats", str(args.repeats),
                "--fact_rounds", str(args.fact_rounds),
                "--solve_rounds", str(args.solve_rounds),
                "--iter_ref", str(args.iter_ref),
                "--perturb_mag", str(args.perturb_mag),
                "--stable_order", str(args.stable_order),
                "--det_par", str(args.det_par),
                "--det_check", str(args.det_check),
                "--strict", str(args.strict),
                "--log_level", "off",
                "--header", "0",
            ]
            t0 = time.time()
            proc = subprocess.Popen(cmd, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
            timed_out = False
            while proc.poll() is None:
                elapsed = time.time() - t0
                if elapsed > args.timeout:
                    proc.kill()
                    timed_out = True
                    break
                time.sleep(5)
                if proc.poll() is None:
                    print(f"# [heartbeat] {name} running {elapsed:.0f}s...", file=sys.stderr, flush=True)
            stdout, stderr = proc.communicate()
            if timed_out:
                msg = f"{name},TIMEOUT_{args.timeout}s"
                out_f.write(msg + "\n")
                out_f.flush()
                print(msg, flush=True)
                continue
            csv_line = None
            for ln in stdout.splitlines():
                if ln.startswith(name + ","):
                    csv_line = ln.strip()
            if proc.returncode == 0 and csv_line:
                out_f.write(csv_line + "\n")
                out_f.flush()
                print(csv_line, flush=True)
            else:
                err = (stderr.strip().splitlines()[-1] if stderr.strip() else f"rc={proc.returncode}")
                msg = f"{name},ERROR,{err}"
                out_f.write(msg + "\n")
                out_f.flush()
                print(msg, flush=True)

if __name__ == "__main__":
    main()
