#!/usr/bin/env python3
"""Run a process tree with a combined RSS budget and a desktop RAM reserve."""
import argparse
import datetime
import json
import os
from pathlib import Path
import resource
import signal
import subprocess
import time


def available_gib():
    for line in Path("/proc/meminfo").read_text().splitlines():
        if line.startswith("MemAvailable:"):
            return int(line.split()[1]) / 1024**2
    raise RuntimeError("MemAvailable is unavailable")


def tree_rss_gib(root_pid):
    processes = {}
    for directory in Path("/proc").iterdir():
        if not directory.name.isdigit():
            continue
        try:
            # The command can contain spaces and parentheses, so split after
            # its final closing parenthesis rather than splitting the full stat.
            fields = (directory / "stat").read_text().rsplit(")", 1)[1].split()
            parent = int(fields[1])
            rss = int(fields[21]) * os.sysconf("SC_PAGE_SIZE")
            processes[int(directory.name)] = (parent, rss)
        except (OSError, ValueError, IndexError):
            continue
    selected = {root_pid}
    while True:
        children = {pid for pid, (parent, _) in processes.items() if parent in selected}
        extended = selected | children
        if extended == selected:
            break
        selected = extended
    return sum(processes[pid][1] for pid in selected if pid in processes) / 1024**3


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rss-gb", type=float, default=6)
    parser.add_argument("--as-gb", type=float, default=6)
    parser.add_argument("--reserve-gb", type=float, default=8)
    parser.add_argument("--report", type=Path, required=True)
    parser.add_argument("--stop-file", type=Path,
                        help="Create this file to stop only this job group safely")
    parser.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    args.stop_file = args.stop_file or args.report.with_suffix(".stop")
    command = args.command[1:] if args.command[:1] == ["--"] else args.command
    if not command or not (0 < args.rss_gb <= 6) or args.as_gb <= 0 or args.reserve_gb < 8:
        parser.error("Command and positive memory caps required; RSS <=6 GiB and reserve >=8 GiB")
    if available_gib() < args.rss_gb + args.reserve_gb:
        parser.error("Insufficient available RAM for the process-tree budget plus desktop reserve")
    if args.stop_file.exists():
        parser.error("Stop file already exists; choose a fresh report/stop path")

    def set_limit():
        limit = int(args.as_gb * 1024**3)
        resource.setrlimit(resource.RLIMIT_AS, (limit, limit))

    start = time.monotonic()
    report = {"started_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
              "command": command, "rss_budget_gib": args.rss_gb,
              "per_process_as_budget_gib": args.as_gb, "desktop_reserve_gib": args.reserve_gb,
              "peak_tree_rss_gib": 0, "minimum_available_gib": available_gib()}
    args.report.parent.mkdir(parents=True, exist_ok=True)
    requested_signal = []
    def request_stop(signum, _frame):
        requested_signal.append(signum)
    signal.signal(signal.SIGINT, request_stop)
    signal.signal(signal.SIGTERM, request_stop)
    child = subprocess.Popen(command, start_new_session=True, preexec_fn=set_limit)
    report.update(child_pid=child.pid, child_process_group=child.pid,
                  stop_file=str(args.stop_file), status="running")
    history = args.report.with_name(args.report.stem + "_" +
        report["started_utc"].replace(":", "").replace(".", "") + ".json")
    def save_report():
        for target in (args.report, history):
            temp = target.with_suffix(target.suffix + ".tmp")
            temp.write_text(json.dumps(report, indent=2) + "\n")
            temp.replace(target)
    def stop_group():
        try:
            os.killpg(child.pid, signal.SIGTERM)
        except ProcessLookupError:
            return
        try:
            child.wait(timeout=3)
        except subprocess.TimeoutExpired:
            pass
        # A root can exit before a worker; clean up the owned group as well.
        try:
            os.killpg(child.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
    returncode = 1
    last_save = start
    try:
        save_report()
        while child.poll() is None:
            rss = tree_rss_gib(child.pid)
            available = available_gib()
            report["peak_tree_rss_gib"] = max(report["peak_tree_rss_gib"], rss)
            report["minimum_available_gib"] = min(report["minimum_available_gib"], available)
            if requested_signal or args.stop_file.exists() or rss > args.rss_gb or available < args.reserve_gb:
                report["stopped_reason"] = (
                    "Requested signal or stop file" if requested_signal or args.stop_file.exists()
                    else "Process-tree RSS exceeded budget or desktop reserve was reached")
                stop_group()
                break
            if time.monotonic() - last_save >= 5:
                save_report()
                last_save = time.monotonic()
            time.sleep(.5)
        returncode = child.wait()
        report["exit_code"] = returncode
    finally:
        stop_group()
        child.wait()
        report["elapsed_seconds"] = time.monotonic() - start
        report["finished_utc"] = datetime.datetime.now(datetime.timezone.utc).isoformat()
        report["status"] = "complete" if returncode == 0 else "stopped_or_failed"
        save_report()
    raise SystemExit(returncode if returncode >= 0 else 128 - returncode)


if __name__ == "__main__":
    main()
