# -*- coding: utf-8 -*-
"""
Reader for single I(V) curves exported from Matrix files as .csv.
"""
import numpy as np
import sidpy as sid
from sidpy.sid import Reader

from .matrix_base import (NAN, filename_metadata, header_dict, make_dataset, read_text_header,
                          spectral_dimension, sweep_ramps)

COLUMNS = ['Current_retrace (A)', 'Current_trace (A)', 'Voltage_retrace (V)', 'Voltage_trace (V)']


class MatrixIVReader(Reader):
    """Reads I(V) curves with trace and retrace columns."""

    def read(self):
        """
        Returns
        -------
        dict of spectra with keys 'Current' (trace) and 'Current [bwd]' (retrace),
        each on its own voltage column.
        """
        comments, first_line = read_text_header(self._input_file_path)
        columns = [col.strip() for col in first_line.split(',')]
        if sorted(columns) != COLUMNS:
            raise ValueError('{} is not a Matrix I(V) .csv file'.format(self._input_file_path))
        values = np.loadtxt(self._input_file_path, delimiter=',', comments=['#', 'C', 'V'], ndmin=2,
                            encoding='latin-1')
        table = {col: values[:, i] for i, col in enumerate(columns)}

        parms = header_dict(comments)
        try:
            x_pos, y_pos = (float(val) for val in parms['Location (m)'].split(','))
        except (KeyError, ValueError):
            x_pos, y_pos = NAN, NAN

        # both sweeps are stored in the same voltage order; the retrace ran the other way
        fwd_ramp, bwd_ramp = sweep_ramps(table['Voltage_trace (V)'])
        datasets = {}
        for key, direction, ramp, tag in (('Current', 'forward', fwd_ramp, 'trace'),
                                          ('Current [bwd]', 'backward', bwd_ramp, 'retrace')):
            channel = 'Current_{} (A)'.format(tag)
            metadata = {'Name': 'Current', 'Direction': direction, 'sweep_ramp': ramp, 'Unit': 'A',
                        'Channel': channel,
                        'X (m)': x_pos, 'Y (m)': y_pos, 'Z (m)': NAN,
                        'Bias (V)': NAN, 'Setpoint (A)': NAN,
                        **filename_metadata(self._input_file_path),
                        **parms}
            dim = spectral_dimension(table['Voltage_{} (V)'.format(tag)], 'Voltage', 'V')
            datasets[key] = make_dataset(table[channel].copy(), key, sid.DataType.SPECTRUM,
                                         'Current', 'A', [dim], metadata)
        return datasets

    def can_read(self):
        """True if the file is a .csv with the I(V) column names."""
        if not self._input_file_path.lower().endswith('.csv'):
            return False
        first_line = read_text_header(self._input_file_path)[1]
        return sorted(col.strip() for col in first_line.split(',')) == COLUMNS
