"""Machine-wide admission control for RAM-heavy steps (preprocessing / export) of concurrent predictions.

with mem_slot(need_gb):   # blocks until a slot is free AND MemAvailable >= need_gb + reserve
    heavy_step()

* Slots are flock()ed files in $MEMGUARD_DIR (default /dev/shm/nnunet_memguard), so all processes on the
  machine (several GPUs, preprocessing and export workers) share them; a crashed process releases its lock.
* The free-RAM check is done while holding the slot and subtracts the needs announced by the other held slots,
  so two steps cannot both be admitted on the same free RAM.
* set_oom_priority(): raise oom_score_adj (allowed without root) so that, if the kernel ever has to kill
  something, it picks a prediction worker and not training, sshd or the desktop.
"""
import contextlib
import fcntl
import os
import time

DIR = os.environ.get("MEMGUARD_DIR", "/dev/shm/nnunet_memguard")
SLOTS = int(os.environ.get("MEMGUARD_SLOTS", "2"))
RESERVE_GB = float(os.environ.get("MEMGUARD_RESERVE_GB", "4"))


def mem_available_gb() -> float:
    with open("/proc/meminfo") as fh:
        for line in fh:
            if line.startswith("MemAvailable:"):
                return int(line.split()[1]) / 1048576
    return 0.0


def set_oom_priority(score: int = 800) -> None:
    try:
        with open("/proc/self/oom_score_adj", "w") as fh:
            fh.write(str(score))
    except OSError:
        pass


def _write(fd: int, gb: float) -> None:
    os.ftruncate(fd, 0)
    os.pwrite(fd, f"{gb:.2f}".encode(), 0)


def _reserved_by_others(mine: int) -> float:
    """Sum of the needs announced by other slots that are currently held (conservative: their steps may
    already be using part of it, which MemAvailable then counts twice)."""
    tot = 0.0
    for i in range(SLOTS):
        if i == mine:
            continue
        try:
            fd = os.open(os.path.join(DIR, f"slot{i}"), os.O_CREAT | os.O_RDWR, 0o666)
        except OSError:
            continue
        try:
            try:
                fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
                fcntl.flock(fd, fcntl.LOCK_UN)  # not held -> any number in it is stale (crashed holder)
            except BlockingIOError:
                tot += float(os.pread(fd, 32, 0).decode() or 0)
        except ValueError:
            pass
        finally:
            os.close(fd)
    return tot


@contextlib.contextmanager
def mem_slot(need_gb: float, poll_s: float = 3.0):
    os.makedirs(DIR, exist_ok=True)
    while True:
        for i in range(SLOTS):
            fd = os.open(os.path.join(DIR, f"slot{i}"), os.O_CREAT | os.O_RDWR, 0o666)
            try:
                fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                os.close(fd)
                continue
            if mem_available_gb() - _reserved_by_others(i) >= need_gb + RESERVE_GB:
                _write(fd, need_gb)
                try:
                    yield
                finally:
                    _write(fd, 0.0)
                    fcntl.flock(fd, fcntl.LOCK_UN)
                    os.close(fd)
                return
            fcntl.flock(fd, fcntl.LOCK_UN)
            os.close(fd)
            break  # slot free but RAM short: wait
        time.sleep(poll_s)
