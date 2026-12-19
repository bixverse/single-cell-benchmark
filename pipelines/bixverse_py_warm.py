"""bixverse (Python) warm start: reopen the store the last cold run left in scratch.
Usage: bixverse_py_warm.py <data_dir> <out_dir> <scratch_dir>"""

import sys
import time
from pathlib import Path

import bixverse as bv

out, scratch = Path(sys.argv[2]), Path(sys.argv[3])
start = time.time()
sc = bv.io.load_existing(scratch / "bixverse")
end = time.time()
with open(out / "steps.csv", "w") as steps:
    steps.write(f"step,start,end\nload,{start},{end}\n")
print(f"cells, genes: {sc.shape}")
