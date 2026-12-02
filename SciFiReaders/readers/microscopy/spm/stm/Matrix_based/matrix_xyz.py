# -*- coding: utf-8 -*-
"""
Reader for height images exported from Matrix files as .xyz text.
"""
import numpy as np
import sidpy as sid
from sidpy.sid import Reader

from .matrix_base import (NAN, filename_metadata, header_dict, leading_float, make_dataset,
                          read_text_header, spatial_dimension)


class MatrixXYZReader(Reader):
    """Reads '# X(nm) Y(nm) Z(m)' text images."""

    def read(self):
        """
        Returns
        -------
        dict with one (ny, nx) image, key 'Z'. Rows are in file order (row 0 is
        taken as the bottom) and the axes hold the X and Y values of the file.
        Rows / columns that are entirely zero were not measured and become NaN.
        So do the zeros at the right end of the first row with data, where a
        partial scan stopped. Other zeros are kept.
        """
        comments, _ = read_text_header(self._input_file_path)
        if not self._is_xyz(comments):
            raise ValueError('{} is not a Matrix .xyz image'.format(self._input_file_path))
        parms = header_dict(comments)
        values = np.loadtxt(self._input_file_path, comments='#', ndmin=2, encoding='latin-1')

        num_cols = int(parms['X resolution'])
        num_rows = int(parms['Y resolution'])
        if values.shape != (num_cols * num_rows, 3):
            raise ValueError('expected {} x {} points with 3 columns, found array of shape {}'.format(
                num_rows, num_cols, values.shape))
        x_grid, y_grid, image = (values[:, i].reshape(num_rows, num_cols) for i in range(3))
        x_vals, y_vals = x_grid[0], y_grid[:, 0]
        if not (np.allclose(x_grid, x_vals) and np.allclose(y_grid, y_vals[:, np.newaxis])):
            raise ValueError('the points are not a row-by-row rectangular grid')

        image = image.copy()
        empty_rows = np.all(image == 0, axis=1)
        empty_cols = np.all(image == 0, axis=0)
        # a partial scan stops within the first row that has data
        stopped_points = 0
        if not empty_rows.all():
            stop_row = int(np.argmin(empty_rows))
            stopped_points = num_cols - 1 - int(np.flatnonzero(image[stop_row])[-1])
            image[stop_row, num_cols - stopped_points:] = np.nan
        image[empty_rows] = np.nan
        image[:, empty_cols] = np.nan

        metadata = {'Name': 'Z', 'Unit': 'm', 'Channel': 'Z(m)', 'Direction': NAN,
                    'scan_dir': NAN,
                    'scan_pixels': [num_cols, num_rows],
                    'scan_range': [leading_float(parms.get('Scan width')) * 1e-9,
                                   leading_float(parms.get('Scan height')) * 1e-9],
                    'scan_offset': [NAN, NAN],
                    'scan_angle': NAN,
                    'bias': leading_float(parms.get('Gap voltage')),
                    'z-controller>setpoint': leading_float(parms.get('Setpoint current')) * 1e-9,
                    'z-controller>setpoint unit': 'A',
                    'empty_rows': int(empty_rows.sum()),
                    'empty_columns': int(empty_cols.sum()),
                    'empty_points_partial_row': stopped_points,
                    **filename_metadata(self._input_file_path),
                    **parms}
        dims = [spatial_dimension(y_vals, 'Y'), spatial_dimension(x_vals, 'X')]
        return {'Z': make_dataset(image, 'Z', sid.DataType.IMAGE, 'Z', 'm', dims, metadata)}

    @staticmethod
    def _is_xyz(comments):
        return (any(line.replace(' ', '') == 'X(nm)Y(nm)Z(m)' for line in comments)
                and {'X resolution', 'Y resolution'} <= set(header_dict(comments)))

    def can_read(self):
        """True if the file is a .xyz text file with the Matrix export header."""
        if not self._input_file_path.lower().endswith('.xyz'):
            return False
        return self._is_xyz(read_text_header(self._input_file_path)[0])
