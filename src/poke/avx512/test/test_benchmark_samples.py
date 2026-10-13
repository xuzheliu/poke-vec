"""Check that warm-up executions are excluded from protocol benchmark samples."""
import os
from pathlib import Path
import re
import statistics
import subprocess
import sys

binary = Path(sys.argv[1]).resolve()
env = dict(os.environ, POKE_BENCH_RAW="1")
result = subprocess.run([str(binary), "3"], env=env, text=True,
                        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, check=True)
assert "benchmark samples=3 warmup=8" in result.stdout, result.stdout
for operation in ("keygen", "encrypt", "decrypt"):
    rows = re.findall(r"bench_sample name=" + operation +
                      r" index=(\d+) ticks=(\d+)", result.stdout)
    assert [int(i) for i, _ in rows] == [0, 1, 2], rows
    median = statistics.median(int(t) for _, t in rows)
    shown = float(re.search(operation + r" median\s*\.+\s*([\d.]+)",
                            result.stdout)[1])
    assert shown == median, (shown, median)
print("protocol raw samples, warm-up exclusion and median PASS")
