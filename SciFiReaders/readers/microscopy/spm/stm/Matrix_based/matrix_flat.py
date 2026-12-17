# -*- coding: utf-8 -*-
"""
Reader for Matrix flat files (FLAT0100): images and single curves.
"""
import os
import re
import struct
from datetime import datetime, timezone

import numpy as np
import sidpy as sid
from sidpy.sid import Reader

from .matrix_base import NAN, make_dataset, spatial_dimension, spectral_dimension, sweep_ramps

MAGIC = b'FLAT0100'


class _Buffer:
    """Little-endian reader; strings are a uint32 length + UTF-16."""

    def __init__(self, raw):
        self.raw, self.pos = raw, 0

    def get(self, fmt):
        vals = struct.unpack_from('<' + fmt, self.raw, self.pos)
        self.pos += struct.calcsize('<' + fmt)
        return vals[0] if len(vals) == 1 else vals

    def text(self):
        size = 2 * self.get('I')
        if self.pos + size > len(self.raw):
            raise ValueError('corrupt flat file: text runs past the end')
        val = self.raw[self.pos:self.pos + size].decode('utf-16-le')
        self.pos += size
        return val


def _convert(type_code, text):
    """Instrument parameters are stored as text with a type code."""
    try:
        if type_code == 1:
            return int(text)
        if type_code == 2:
            return float(text)
    except ValueError:
        return text
    if type_code == 3 and text in ('true', 'false'):
        return text == 'true'
    return text


class MatrixFlatReader(Reader):
    """Reads flat files; images and curves are told apart by the axes in the file."""

    def read(self):
        """
        Returns
        -------
        dict of sidpy.Dataset.
        Images: (ny, nx), keys '<channel> <forward|backward> <up|down>', row 0 at
        the bottom and column 0 at the left. Directions without data are left out.
        Curves: keys '<channel>' and '<channel> [bwd]' on one shared sweep axis.
        Points that were not measured are NaN.
        """
        parsed = self._parse()
        axes = parsed['axes']
        if len(axes) == 2 and axes[0]['parent'] == axes[1]['name']:
            return self._images(parsed)
        if len(axes) == 1:
            return self._curves(parsed)
        raise NotImplementedError('flat files with axes {} are not supported'.format(
            [axis['name'] for axis in axes]))

    def _parse(self):
        with open(self._input_file_path, 'rb') as file_handle:
            buf = _Buffer(file_handle.read())
        if buf.raw[:8] != MAGIC:
            raise ValueError('{} is not a Matrix flat file'.format(self._input_file_path))
        buf.pos = 8

        axes = []
        for _ in range(buf.get('I')):
            axis = {'name': buf.text(), 'parent': buf.text(), 'unit': buf.text(),
                    'clocks': buf.get('I')}
            axis['raw_start'], axis['raw_increment'] = buf.get('ii')
            axis['start'], axis['increment'] = buf.get('dd')
            axis['mirrored'] = buf.get('I')
            axes.append(axis)
            if buf.get('I'):
                raise NotImplementedError('flat files with table sets are not supported')

        channel = {'name': buf.text(), 'transfer_function': buf.text(), 'unit': buf.text()}
        factors = {}
        for _ in range(buf.get('I')):
            name = buf.text()
            factors[name] = buf.get('d')
        views = [buf.get('I') for _ in range(buf.get('I'))]
        timestamp = buf.get('Q')
        info = buf.text()

        expected, count = buf.get('II')
        if expected != int(np.prod([axis['clocks'] for axis in axes])) or count > expected:
            raise ValueError('point counts do not match the axes')
        raw = np.frombuffer(buf.raw, '<i4', count, buf.pos)
        buf.pos += 4 * count
        values = np.full(expected, np.nan)
        values[:count] = self._scale(raw, channel['transfer_function'], factors)
        offsets = [buf.get('dd') for _ in range(buf.get('I'))]

        head = ('Experiment', 'Experiment version', 'Experiment description', 'Experiment file',
                'Flattener', 'Software', 'Profile', 'User', 'Result file')
        general = {name: buf.text() for name in head}
        run, cycle = buf.get('II')
        settings = {}
        for _ in range(buf.get('I')):
            section = settings.setdefault(buf.text(), {})
            for _ in range(buf.get('I')):
                name, type_code, unit = buf.text(), buf.get('I'), buf.text()
                section[name] = {'value': _convert(type_code, buf.text()), 'unit': unit}
        deployment = {}
        for _ in range(buf.get('I')):
            section = deployment.setdefault(buf.text(), {})
            for _ in range(buf.get('I')):
                name = buf.text()
                section[name] = buf.text()
        if buf.pos != len(buf.raw):
            raise ValueError('corrupt flat file: {} unread bytes'.format(len(buf.raw) - buf.pos))

        # 'Default::XYScanner_3::X' -> settings of the sections ending in '_3'
        match = re.search(r'_(\d+)(?:::|$)', axes[0]['name'])
        suffix = '_' + match.group(1) if match else ''

        def setting(section, name, field='value'):
            return settings.get(section + suffix, {}).get(name, {}).get(field, NAN)

        when = datetime.fromtimestamp(timestamp, tz=timezone.utc)
        common = {'bias': setting('GapVoltageControl', 'Voltage'),
                  'z-controller>setpoint': setting('Regulator', 'Setpoint_1'),
                  'z-controller>setpoint unit': setting('Regulator', 'Setpoint_1', 'unit'),
                  'rec_date': when.strftime('%Y-%m-%d'),
                  'rec_time': when.strftime('%H:%M:%S UTC'),
                  'timestamp': timestamp,
                  'file_name': os.path.basename(self._input_file_path),
                  'file_number': run, 'file_index': cycle,
                  **general,
                  'transfer_function': channel['transfer_function'],
                  'transfer_parameters': factors,
                  'axes': axes, 'views': views, 'offsets': offsets, 'info': info,
                  'expected_points': expected, 'measured_points': count,
                  'instrument_settings': settings, 'channel_settings': deployment}
        for entry in info.split(';'):
            key, sep, val = entry.partition('=')
            if sep:
                common[key] = val
        return {'axes': axes, 'channel': channel, 'values': values, 'offsets': offsets,
                'common': common, 'setting': setting}

    @staticmethod
    def _scale(raw, function, pars):
        if function != 'TFF_MultiLinear1D':
            raise NotImplementedError('transfer function {} is not supported'.format(function))
        return ((pars['Raw_1'] - pars['PreOffset']) * (raw.astype(float) - pars['Offset'])
                / (pars['NeutralFactor'] * pars['PreFactor']))

    @staticmethod
    def _axis_values(axis):
        # a mirrored axis counts the forward and the backward points
        num = axis['clocks'] // 2 if axis['mirrored'] else axis['clocks']
        return axis['start'] + axis['increment'] * np.arange(num)

    def _images(self, parsed):
        x_axis, y_axis = parsed['axes']
        channel, setting = parsed['channel'], parsed['setting']
        x_vals, y_vals = self._axis_values(x_axis), self._axis_values(y_axis)
        lines = parsed['values'].reshape(y_axis['clocks'], x_axis['clocks'])
        num_cols, num_rows = len(x_vals), len(y_vals)

        y_parts = {'up': lines[:num_rows]}
        if y_axis['mirrored']:
            y_parts['down'] = lines[num_rows:][::-1]
        dims = [spatial_dimension((y_vals - y_vals[0]) * 1e9, 'Y'),
                spatial_dimension((x_vals - x_vals[0]) * 1e9, 'X')]
        datasets = {}
        for scan_dir, part in y_parts.items():
            x_parts = {'forward': part[:, :num_cols]}
            if x_axis['mirrored']:
                x_parts['backward'] = part[:, num_cols:][:, ::-1]
            for direction, image in x_parts.items():
                if not np.isfinite(image).any():
                    continue
                key = '{} {} {}'.format(channel['name'], direction, scan_dir)
                metadata = {'Name': channel['name'], 'Unit': channel['unit'],
                            'Channel': channel['name'], 'Direction': direction, 'scan_dir': scan_dir,
                            'scan_pixels': [num_cols, num_rows],
                            'scan_range': [setting('XYScanner', 'Width'),
                                           setting('XYScanner', 'Height')],
                            'scan_offset': [setting('XYScanner', 'X_Offset'),
                                            setting('XYScanner', 'Y_Offset')],
                            'scan_angle': setting('XYScanner', 'Angle'),
                            **parsed['common']}
                datasets[key] = make_dataset(image.copy(), key, sid.DataType.IMAGE, channel['name'],
                                             channel['unit'], dims, metadata)
        return datasets

    def _curves(self, parsed):
        axis, channel = parsed['axes'][0], parsed['channel']
        sweep, values = self._axis_values(axis), parsed['values']
        num = len(sweep)
        parts = {'forward': values[:num]}
        if axis['mirrored']:
            parts['backward'] = values[num:][::-1]
        ramps = dict(zip(('forward', 'backward'), sweep_ramps(sweep)))
        name = axis['name'].split('::')[-1]
        name = {'V': 'Voltage'}.get(name, name)
        x_pos, y_pos = parsed['offsets'][0] if len(parsed['offsets']) == 1 else (NAN, NAN)
        datasets = {}
        for direction, curve in parts.items():
            if not np.isfinite(curve).any():
                continue
            key = channel['name'] + (' [bwd]' if direction == 'backward' else '')
            metadata = {'Name': channel['name'], 'Direction': direction,
                        'sweep_ramp': ramps[direction],
                        'Unit': channel['unit'], 'Channel': channel['name'],
                        'X (m)': x_pos, 'Y (m)': y_pos, 'Z (m)': NAN,
                        'Bias (V)': parsed['common']['bias'],
                        'Setpoint (A)': parsed['common']['z-controller>setpoint'],
                        **parsed['common']}
            datasets[key] = make_dataset(curve.copy(), key, sid.DataType.SPECTRUM, channel['name'],
                                         channel['unit'],
                                         [spectral_dimension(sweep, name, axis['unit'])], metadata)
        return datasets

    def can_read(self):
        """True if the file starts with FLAT0100 (flat files may have no extension)."""
        with open(self._input_file_path, 'rb') as file_handle:
            return file_handle.read(8) == MAGIC
