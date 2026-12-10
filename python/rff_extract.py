"""Extract the RFF-SP v5 archive (Zenodo 10.5281/zenodo.6016583) into data/rff_sp,
without the death rates (not needed). Usage: python -I python/rff_extract.py <data/rff_sp>"""

import sys
from pathlib import Path

import py7zr

p = Path(sys.argv[1]).resolve()
with py7zr.SevenZipFile(p / "rffsps_v5.7z") as z:
    names = [n for n in z.getnames() if not n.startswith("death_rates")]
with py7zr.SevenZipFile(p / "rffsps_v5.7z") as z:
    z.extract(path=p, targets=names)
print(len(names), "entries extracted")
