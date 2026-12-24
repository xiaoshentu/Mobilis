"""Shared process-pool budgeting for the application and external drivers."""
import os
import sys

def worker_count(requested, tasks=None, *, platform=None):
    n = max(1, int(requested or 1))
    if (platform or sys.platform) == "win32":
        n = min(n, 61)
    cap = os.getenv("MOBILIS_MAX_WORKERS", "").strip()
    if cap:
        if not cap.isdecimal() or int(cap) < 1:
            raise ValueError("MOBILIS_MAX_WORKERS must be a positive integer")
        n = min(n, int(cap))
    return n if tasks is None else min(n, max(1, int(tasks)))


def mdrun_threads(requested, *, platform=None):
    """Windows gives one process a single group of at most 64 logical processors. More mdrun threads than that
    overload the group and slow the run by orders of magnitude. MOBILIS_MD_THREADS sets another limit."""
    n = max(1, int(requested or 1))
    cap = os.getenv("MOBILIS_MD_THREADS", "").strip()
    if cap:
        if not cap.isdecimal() or int(cap) < 1:
            raise ValueError("MOBILIS_MD_THREADS must be a positive integer")
        return min(n, int(cap))
    return min(n, 64) if (platform or sys.platform) == "win32" else n
