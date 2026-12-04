from pathlib import Path
from hashlib import file_digest
import gzip
import json
import sys

import numpy as np

archive, run = Path(sys.argv[1]), sys.argv[2]
folder = archive / run
manifest = json.loads((folder / 'manifest.json').read_text())
receipt = json.loads((archive / manifest['receipt']).read_text())
center = int(receipt['observer_native_address'])-int(receipt['key_offset_base'])
with (folder / receipt['route']).open("rb") as stream:
    assert file_digest(stream, "sha256").hexdigest() == receipt['route_file_sha256']
with gzip.open(folder / receipt['route'], 'rt') as stream:
    path = np.loadtxt(stream, dtype=np.int64)
length = receipt['last_exact_version']
assert path.shape == (length, 4)
assert path[0,0] == center and path[-1,3] == receipt['deepest_origin_key_offset']
assert np.array_equal(path[:,1], np.arange(length,0,-1))
assert np.array_equal(path[:-1,3], path[1:,0])
counts = manifest['owners']
def array(name, dtype, widths):
    return np.memmap(folder / 'material' / name, mode='r', dtype=dtype, shape=widths)
keys = array('keys.u64', '<u8', counts)
source, target = np.searchsorted(keys, path[:,[0,3]]).T
assert np.array_equal(keys[source], path[:,0]) and np.array_equal(keys[target], path[:,3])
slots = path[:,2]
assert np.all((slots>=0) & (slots<3))
g = array('neighbors.u32','<u4',(counts,3))
r = array('reverse.u8','u1',(counts,3))
core = array('core-mask.u8','u1',counts)
rows = array('rows.u8','u1',(counts,48))
reverse = r[source,slots]
assert np.array_equal(g[source,slots], target)
assert np.all(reverse<3) and np.array_equal(g[target,reverse], source)
assert np.all((rows[source,7]>>slots)&1) and np.all((rows[target,7]>>reverse)&1)
assert np.all(core[source]) and np.all(core[target])
assert rows[target[-1],0] == receipt['deepest_origin_load']
print(run, 'each of', length, 'listed handoffs uses a reciprocal enrolled edge inside the reporting core and each version decrements by one. The final address and initial load match the named deepest origin.')
