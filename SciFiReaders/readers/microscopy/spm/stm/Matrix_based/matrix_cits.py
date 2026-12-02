# -*- coding: utf-8 -*-
"""
Reader for I(V) grids (CITS) exported from Matrix files as .csv.
"""
import re
import warnings

import numpy as np
import sidpy as sid
from sidpy.sid import Reader

from .matrix_base import (NAN, filename_metadata, header_dict, make_dataset, read_text_header,
                          spatial_dimension, spectral_dimension, sweep_ramps)

COLUMNS = ['Y_pixel', 'X_pixel', 'Voltage (V)', 'Current_trace (A)', 'Current_retrace (A)']


class MatrixCITSReader(Reader):
    """Reads I(V) grids with trace and retrace columns."""

    def read(self, size_nm=None):
        """
        Parameters
        ----------
        size_nm : (width, height), optional
            Size of the grid in nm; the files do not contain it. Without it the
            spatial axes are pixel numbers and the metadata has (nan, nan).

        Returns
        -------
        dict of (ny, nx, points) spectral images with keys 'Current' (trace) and
        'Current [bwd]' (retrace). Rows are in file order (row 0 is taken as the
        bottom). Both use the one voltage column of the file. Missing points are NaN.
        """
        comments, first_line = read_text_header(self._input_file_path)
        if [col.strip() for col in first_line.split(',')] != COLUMNS:
            raise ValueError('{} is not a Matrix CITS .csv file'.format(self._input_file_path))
        parms = header_dict(comments)
        shape = self._shape(parms)
        num_rows, num_cols, num_points = shape

        values = np.loadtxt(self._input_file_path, delimiter=',', comments=['#', 'Y'], ndmin=2,
                            encoding='latin-1')
        rows, cols = values[:, 0].astype(int), values[:, 1].astype(int)
        if rows.min() < 0 or cols.min() < 0 or rows.max() >= num_rows or cols.max() >= num_cols:
            raise ValueError('pixel numbers do not fit the dimensions in the header')
        # the points of one pixel are consecutive: number them within each pixel
        pixel = rows * num_cols + cols
        starts = np.flatnonzero(np.r_[True, pixel[1:] != pixel[:-1]])
        lengths = np.diff(np.r_[starts, len(pixel)])
        point = np.arange(len(pixel)) - np.repeat(starts, lengths)
        if len(np.unique(pixel[starts])) != len(starts) or point.max() >= num_points:
            raise ValueError('the points do not fit the dimensions in the header')

        cube = np.full(shape + (3,), np.nan)
        cube[rows, cols, point] = values[:, 2:]
        pixel_volts = cube[..., 0].reshape(-1, num_points)
        measured = np.isfinite(pixel_volts)
        complete = np.flatnonzero(measured.all(axis=1))
        if len(complete) == 0:
            raise ValueError('no pixel has a complete voltage sweep')
        voltage = pixel_volts[complete[0]].copy()
        if not np.allclose(np.where(measured, pixel_volts, voltage), voltage):
            warnings.warn('The voltage differs between pixels; the axis is from the first complete pixel')

        if size_nm is None:
            size = (NAN, NAN)
            x_dim = spatial_dimension(np.arange(num_cols), 'X', 'px')
            y_dim = spatial_dimension(np.arange(num_rows), 'Y', 'px')
        else:
            size = (float(size_nm[0]), float(size_nm[1]))
            x_dim = spatial_dimension(np.arange(num_cols) * size[0] / num_cols, 'X')
            y_dim = spatial_dimension(np.arange(num_rows) * size[1] / num_rows, 'Y')

        fwd_ramp, bwd_ramp = sweep_ramps(voltage)
        datasets = {}
        for i, (key, direction, ramp) in enumerate((('Current', 'forward', fwd_ramp),
                                                    ('Current [bwd]', 'backward', bwd_ramp)), start=1):
            metadata = {'Name': 'Current', 'Direction': direction, 'sweep_ramp': ramp, 'Unit': 'A',
                        'Channel': COLUMNS[2 + i],
                        'dim_px': [num_cols, num_rows],
                        'size_nm': size,
                        'size_xy': [size[0] * 1e-9, size[1] * 1e-9],
                        'pos_xy': [NAN, NAN], 'angle': NAN,
                        'num_sweep_signal': num_points, 'sweep_signal': 'Voltage (V)',
                        'Bias (V)': NAN, 'Setpoint (A)': NAN,
                        **filename_metadata(self._input_file_path),
                        **parms}
            dims = [y_dim, x_dim, spectral_dimension(voltage, 'Voltage', 'V')]
            datasets[key] = make_dataset(cube[..., i].copy(), key, sid.DataType.SPECTRAL_IMAGE,
                                         'Current', 'A', dims, metadata)
        return datasets

    @staticmethod
    def _shape(parms):
        text = next((val for key, val in parms.items() if key.startswith('Data Dimensions')), '')
        numbers = re.findall(r'\d+', text)
        if len(numbers) != 3:
            raise ValueError("no 'Data Dimensions (Y, X, Z)' in the header")
        return tuple(int(num) for num in numbers)

    def can_read(self):
        """True if the file is a .csv with the CITS column names."""
        if not self._input_file_path.lower().endswith('.csv'):
            return False
        first_line = read_text_header(self._input_file_path)[1]
        return [col.strip() for col in first_line.split(',')] == COLUMNS
