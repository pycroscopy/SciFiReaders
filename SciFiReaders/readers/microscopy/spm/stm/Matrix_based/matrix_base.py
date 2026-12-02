# -*- coding: utf-8 -*-
"""
Helpers shared by the readers for files exported from Scienta Omicron Matrix data.
"""
import os
import re

import numpy as np
import sidpy as sid
from sidpy.sid import Dimension, DimensionType

NAN = float('nan')


def read_text_header(file_path, max_lines=50):
    """
    Returns (comments, first_line): the leading '#' lines without the '#', and
    the first line that is neither a comment nor empty ('' if there is none).
    """
    comments = []
    with open(file_path, 'r', encoding='latin-1') as file_handle:
        for _ in range(max_lines):
            line = file_handle.readline(4096)
            if not line:
                break
            line = line.strip()
            if line.startswith('#'):
                comments.append(line[1:].strip())
            elif line:
                return comments, line
    return comments, ''


def header_dict(comments):
    """'key: value' comment lines as a dict of strings."""
    parms = {}
    for line in comments:
        key, sep, value = line.partition(':')
        if sep:
            parms[key.strip()] = value.strip()
    return parms


def leading_float(text):
    """Number at the start of a header value such as '0.300 V', NaN if there is none."""
    match = re.match(r'\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)', text or '')
    return float(match.group(1)) if match else NAN


def filename_metadata(file_path):
    """
    Date, time and the two numbers of '<name>_2023Jan19-092725_...--323_1...'.
    The numbers are stored without interpretation; missing entries are NaN.
    """
    name = os.path.basename(file_path)
    date = re.search(r'(\d{4}[A-Za-z]{3}\d{2})-(\d{6})', name)
    number = re.search(r'--(\d+)_(\d+)', name)
    return {'file_name': name,
            'rec_date': date.group(1) if date else NAN,
            'rec_time': date.group(2) if date else NAN,
            'file_number': int(number.group(1)) if number else NAN,
            'file_index': int(number.group(2)) if number else NAN}


def sweep_ramps(sweep):
    """(forward, backward) direction of the sweep in time, as for the Nanonis readers."""
    steps = np.diff(sweep)
    if np.any(steps > 0) and np.any(steps < 0):
        return 'mixed', 'mixed'
    if sweep[-1] >= sweep[0]:
        return 'increasing', 'decreasing'
    return 'decreasing', 'increasing'


def spatial_dimension(values, name, units='nm'):
    return Dimension(np.asarray(values, dtype=float), name=name, quantity='Length', units=units,
                     dimension_type=DimensionType.SPATIAL)


def spectral_dimension(values, name, units):
    return Dimension(np.asarray(values, dtype=float), name=name, quantity=name, units=units,
                     dimension_type=DimensionType.SPECTRAL)


def make_dataset(data, title, data_type, quantity, units, dimensions, metadata):
    """sidpy.Dataset with everything the Matrix readers set."""
    dataset = sid.Dataset.from_array(data, title=title)
    dataset.data_type = data_type
    dataset.quantity = quantity
    dataset.units = units
    for axis, dimension in enumerate(dimensions):
        dataset.set_dimension(axis, dimension)
    dataset.original_metadata = metadata
    return dataset
