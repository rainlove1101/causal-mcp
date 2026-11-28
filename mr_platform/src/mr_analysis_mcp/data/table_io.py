"""Read association tables without silently mangling ambiguous headers."""
from pathlib import Path
import pandas as pd


def read_association_table(path, sep=None):
    path = Path(path)
    sep = sep or ("," if ".csv" in [s.lower() for s in path.suffixes] else "\t")
    # header=None preserves the actual header as data, including repeated names;
    # compression='infer' covers the same compressed formats as the full read.
    header = pd.read_csv(path, sep=sep, header=None, nrows=1, dtype=str,
                         keep_default_na=False, compression="infer").iloc[0]
    names = [str(name).strip().casefold() for name in header]
    if len(set(names)) != len(names):
        raise ValueError("Duplicate association column names in raw file header")
    return pd.read_csv(path, sep=sep, compression="infer")
