#!/usr/bin/env python3
"""Record wall time and child-process peak RSS without installing extra tools."""

import argparse
import json
from pathlib import Path
import resource
import subprocess
import sys
import time

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--report", type=Path, required=True)
parser.add_argument("command", nargs=argparse.REMAINDER)
args = parser.parse_args()
command = args.command[1:] if args.command[:1] == ["--"] else args.command
if not command:
    parser.error("a command is required")
start = time.monotonic()
result = subprocess.run(command)
usage = resource.getrusage(resource.RUSAGE_CHILDREN)
report = {"command": command, "exit_code": result.returncode,
          "wall_seconds": round(time.monotonic() - start, 3),
          "peak_child_rss_mib": round(usage.ru_maxrss / 1024, 3),
          "user_cpu_seconds": round(usage.ru_utime, 3),
          "system_cpu_seconds": round(usage.ru_stime, 3),
          "container_cpu_limit": 2, "container_memory_limit_gib": 8}
args.report.parent.mkdir(parents=True, exist_ok=True)
args.report.write_text(json.dumps(report, indent=2) + "\n")
print("RESOURCE " + json.dumps(report, sort_keys=True), flush=True)
sys.exit(result.returncode if result.returncode >= 0 else 128 - result.returncode)
