"""Output rule of the Track B scripts: a run writes into a new folder, and that folder appears complete or not at all."""
import os
import secrets
import shutil
from contextlib import contextmanager
from pathlib import Path


@contextmanager
def new_folder(out_dir):
    """Yield a folder <out_dir>.partial-<random> beside out_dir; rename it to out_dir when the block ends without an
    error, remove it otherwise. out_dir must not exist, so nothing is ever overwritten. A killed process may leave the
    .partial- folder behind; it can be deleted."""
    out_dir = Path(out_dir)
    if os.path.lexists(out_dir) or not out_dir.name:
        raise FileExistsError(f"{out_dir.name or out_dir} exists already; name a new folder (nothing is ever overwritten)")
    out_dir.parent.mkdir(parents=True, exist_ok=True)
    staging = out_dir.parent / f"{out_dir.name}.partial-{secrets.token_hex(4)}"
    staging.mkdir()
    try:
        yield staging
        if os.path.lexists(out_dir):
            raise FileExistsError(f"{out_dir.name} appeared during the run; nothing was written into it")
        os.rename(staging, out_dir)
    finally:
        if staging.exists():
            shutil.rmtree(staging, ignore_errors=True)


def write_durably(path, data: bytes):
    """Create a file (never replace one) and push it to the disk before the folder is renamed."""
    with open(path, "xb") as fh:
        fh.write(data)
        fh.flush()
        os.fsync(fh.fileno())
