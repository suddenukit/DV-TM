"""Convert one Open-H-RF track to MATLAB without requiring HDF5 plugins there.

Run: uv run --with h5py --with hdf5plugin --with scipy \
         data/convert_openhrf_to_mat.py data/L7_DW_TheGB.hdf5
"""

import argparse
from pathlib import Path

import h5py
import hdf5plugin  # Registers the Blosc decoder used by the source file.
import numpy as np
from scipy.io import savemat


def read_group(group):
    result = {}
    for name, item in group.items():
        if isinstance(item, h5py.Group):
            result[name] = read_group(item)
        elif h5py.check_string_dtype(item.dtype) is not None:
            result[name] = item.asstr()[()]
        else:
            result[name] = item[()]
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    args = parser.parse_args()
    destination = args.source.with_suffix(".mat")
    if destination.exists():
        raise FileExistsError(f"Will not overwrite {destination}")

    with h5py.File(args.source, "r") as source:
        track = source["tracks/track_0"]
        raw = track["data/raw_data"][()]
        if raw.ndim != 5 or raw.shape[-1] != 1:
            raise ValueError("This converter expects RF: frame, tx, sample, element, 1")
        # MATLAB layout: sample, receive element, transmit event, frame.
        rf = np.transpose(raw[..., 0], (2, 3, 1, 0))
        output = {
            "RFdata": rf,
            "scan": read_group(track["scan"]),
            "probe": read_group(source["probe"]),
            "metadata": read_group(source["metadata"]),
            "source_file": args.source.name,
            "RFdata_axes": "sample, receive element, transmit event, frame",
        }
    savemat(destination, output, do_compression=True, oned_as="column")
    print(f"Saved {destination}; RFdata shape = {rf.shape}; dtype = {rf.dtype}")
    print(f"All samples finite: {np.isfinite(rf).all()}")
    print(f"RF range: [{rf.min()}, {rf.max()}]")
    print("scan:", output["scan"])


if __name__ == "__main__":
    main()
