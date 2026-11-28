"""One coordinate convention for the supported human autosomal workflows."""
import re


def normalize_autosome(value):
    label = str(value).strip().upper()
    if label.startswith('CHR'):
        label = label[3:]
    if not re.fullmatch(r'(?:[1-9]|1[0-9]|2[0-2])(?:\.0)?', label):
        raise ValueError('Coordinates support human autosomes 1-22 only; X/Y/MT and invalid chromosome labels are unsupported')
    return int(float(label))
