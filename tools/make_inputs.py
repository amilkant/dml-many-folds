"""Recreate just the draws for the two designs originally simulated with NumPy.
Usage from the repository root: python tools/make_inputs.py [target_folder]
No outcome, fit, simulation statistic, or estimation code is imported.
"""
from pathlib import Path
import argparse
import struct
import numpy as np
import hashlib

EXPECTED = {
    "plm.mat":"5f7eb3e2054b417087af7ce620bc7de9513f83d7a1764227e45147333635a457",
    "plivm.mat":"3ef497987da0a29dae2dc24609fcb4917d2ce34f00de987d81170ea41e9fdd81",
}

def generator(seed):
    return np.random.Generator(np.random.PCG64(seed))

def check_file(path):
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1024 * 1024), b""):
            digest.update(block)
    if digest.hexdigest() != EXPECTED[path.name]:
        raise ValueError(f"Unexpected contents in {path}. Use the pinned NumPy version and a fresh destination.")
    print(f"PASS {path.name}  {digest.hexdigest()}")

def save_v4(target, arrays):
    """MAT v4 real, dense, column-major double arrays."""
    with target.open('xb') as f:
        for name, arr in arrays.items():
            key = name.encode("ascii") + b"\0"
            f.write(struct.pack("<5i", 0, *arr.shape, 0, len(key)))
            f.write(key)
            np.ascontiguousarray(arr.T, dtype="<f8").tofile(f)

def simulate_inputs(target, iv, R, n=3000):
    dest = target / ('plivm.mat' if iv else 'plm.mat')
    if dest.exists():
        if R == 2000:
            check_file(dest)
            return
        raise FileExistsError(f'Use a fresh target folder for a short run. Found {dest}.')
    seeds = (28122027, 28122026) if iv else (2812202609, 2812202608)
    rng = generator(seeds[1])
    data = {k:np.empty((n,R+1),order='F') for k in ('XVUT' if iv else 'XVU')}
    for i in range(R+1):
        src = generator(seeds[0]) if i==0 else rng
        data['X'][:,i] = src.random(n)
        data['V'][:,i], data['U'][:,i] = src.standard_normal((2,n))
        if iv:
            data['T'][:,i] = 2.*src.integers(2,size=n)-1.
    save_v4(dest, data)
    if R == 2000:
        check_file(dest)
    print(f'{dest.name}: one independent pilot and {R} samples (n={n}).')

if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('target', type=Path, nargs='?', default=Path(__file__).resolve().parents[1]/'inputs')
    parser.add_argument('--draws', type=int, default=2000)
    args = parser.parse_args()
    if not 1 <= args.draws <= 2000:
        parser.error('Use 1 to 2000 draws.')
    args.target.mkdir(parents=True,exist_ok=True)
    for iv in [False,True]:
        simulate_inputs(args.target,iv,args.draws)
