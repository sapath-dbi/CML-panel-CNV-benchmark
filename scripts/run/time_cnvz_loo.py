import ctypes
import os
import subprocess
import sys
import time
from ctypes import wintypes

PROD = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


class Counters(ctypes.Structure):
    _fields_ = [("cb", wintypes.DWORD), ("PageFaultCount", wintypes.DWORD), ("PeakWorkingSetSize", ctypes.c_size_t),
                ("WorkingSetSize", ctypes.c_size_t), ("QuotaPeakPagedPoolUsage", ctypes.c_size_t), ("QuotaPagedPoolUsage", ctypes.c_size_t),
                ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t), ("QuotaNonPagedPoolUsage", ctypes.c_size_t), ("PagefileUsage", ctypes.c_size_t),
                ("PeakPagefileUsage", ctypes.c_size_t)]


rows = ["panel\twall_s\tpeak_mib"]
for panel in ("V1",):
    t0 = time.perf_counter()
    p = subprocess.Popen([sys.executable, "-B", os.path.join(PROD, "scripts", "cnvz_loo.py"), panel])
    rc = p.wait()
    wall = time.perf_counter() - t0
    if rc:
        sys.exit(rc)
    c = Counters()
    c.cb = ctypes.sizeof(c)
    if not ctypes.windll.kernel32.K32GetProcessMemoryInfo(wintypes.HANDLE(int(p._handle)), ctypes.byref(c), c.cb):
        sys.exit("memory counters unavailable")
    rows.append(f"{panel}\t{round(wall)}\t{round(c.PeakWorkingSetSize / 1048576)}")
open(os.path.join(PROD, "resources", "cnvz_loo_timing.tsv"), "w", newline="\n").write("\n".join(rows) + "\n")
print("\n".join(rows))
