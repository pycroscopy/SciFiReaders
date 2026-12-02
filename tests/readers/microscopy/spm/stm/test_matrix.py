# -*- coding: utf-8 -*-
"""Tests of the Matrix based readers with small files written by the tests."""
import os
import struct
import tempfile
import unittest

import numpy as np
import sidpy
import SciFiReaders as sr

STEM = 'default_2023Jan19-092725_STM-STM_AtomManipulation--12_3'


def text(val):
    return struct.pack('<I', len(val)) + val.encode('utf-16-le')


def flat_bytes(axes, raw, expected, offsets=()):
    """FLAT0100 file: axes = [(name, parent, unit, clocks, start, increment)], all mirrored."""
    out = b'FLAT0100' + struct.pack('<I', len(axes))
    for name, parent, unit, clocks, start, inc in axes:
        out += text(name) + text(parent) + text(unit)
        out += struct.pack('<IiiddII', clocks, 0, 1, start, inc, 1, 0)
    out += text('Z 3') + text('TFF_MultiLinear1D') + text('m')
    pars = {'NeutralFactor': 10., 'Offset': 0., 'PreFactor': 2., 'PreOffset': -20., 'Raw_1': 0.}
    out += struct.pack('<I', len(pars))
    for key, val in pars.items():       # value = raw
        out += text(key) + struct.pack('<d', val)
    out += struct.pack('<IIQ', 1, 3, 1790090855) + text('Sample=Au;CreationComment=')
    out += struct.pack('<II', expected, len(raw)) + np.asarray(raw, '<i4').tobytes()
    out += struct.pack('<I', len(offsets))
    for pos in offsets:
        out += struct.pack('<dd', *pos)
    for i in range(9):
        out += text('head{}'.format(i))
    out += struct.pack('<II', 18, 1)
    sections = {'GapVoltageControl_3': [('Voltage', 2, 'V', '0.1')],
                'Regulator_3': [('Setpoint_1', 2, 'A', '5e-11')],
                'XYScanner_3': [('Angle', 2, 'deg', '30'), ('X_Retrace', 3, '', 'true')]}
    out += struct.pack('<I', len(sections))
    for name, pars in sections.items():
        out += text(name) + struct.pack('<I', len(pars))
        for key, code, unit, val in pars:
            out += text(key) + struct.pack('<I', code) + text(unit) + text(val)
    return out + struct.pack('<I', 1) + text('Z_3') + struct.pack('<I', 1) + text('Name') + text('Z 3')


class TestMatrix(unittest.TestCase):

    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)

    def write(self, name, content):
        path = os.path.join(self._tmp.name, name)
        with open(path, 'wb') as file_handle:
            file_handle.write(content if isinstance(content, bytes) else content.encode())
        return path

    def check_auto(self, path, cls):
        selected, matches = sr.AutoReader.select(path)
        self.assertIs(selected, cls)
        self.assertEqual(matches, [cls])

    def test_xyz(self):
        image = np.array([[0, 0, 0], [0, 2, 3], [4, 5, 6]], dtype=float)
        header = ('# Gap voltage: -0.300 V\r\n# Setpoint current: 0.025 nA\r\n# Scan width: 2.000 nm\r\n'
                  '# Scan height: 2.000 nm\r\n# X resolution: 3\r\n# Y resolution: 3\r\n#\r\n'
                  '# X(nm) Y(nm) Z(m)\r\n')
        body = ''.join('{} {} {}\r\n'.format(x, y, image[y, x]) for y in range(3) for x in range(3))
        path = self.write(STEM + '.xyz', header + body)
        self.check_auto(path, sr.MatrixXYZReader)
        ds = sr.MatrixXYZReader(path).read()['Z']
        # empty row -> NaN; the single zero is kept; no flip
        np.testing.assert_array_equal(np.asarray(ds), [[np.nan] * 3, [0, 2, 3], [4, 5, 6]])
        self.assertEqual(ds.data_type, sidpy.DataType.IMAGE)
        np.testing.assert_array_equal(ds.dim_0.values, [0, 1, 2])
        np.testing.assert_array_equal(ds.dim_1.values, [0, 1, 2])
        meta = ds.original_metadata
        self.assertEqual(meta['bias'], -0.3)
        self.assertAlmostEqual(meta['z-controller>setpoint'], 25e-12, delta=1e-20)
        self.assertEqual((meta['file_number'], meta['file_index']), (12, 3))
        self.assertTrue(np.isnan(meta['scan_angle']))

    def test_xyz_empty_column(self):
        header = '# X resolution: 2\n# Y resolution: 2\n# X(nm) Y(nm) Z(m)\n'
        path = self.write('a.xyz', header + '0 0 0\n1 0 5\n0 1 0\n1 1 6\n')
        ds = sr.MatrixXYZReader(path).read()['Z']
        np.testing.assert_array_equal(np.asarray(ds), [[np.nan, 5], [np.nan, 6]])

    def test_xyz_partial_row(self):
        header = '# X resolution: 4\n# Y resolution: 3\n# X(nm) Y(nm) Z(m)\n'
        image = [[0, 0, 0, 0], [5, 0, 6, 0], [7, 8, 9, 0]]
        for rows, expected in ((image, [[np.nan] * 4, [5, 0, 6, np.nan], [7, 8, 9, np.nan]]),
                               ([[1, 0, 0, 0], [2, 3, 4, 0], [5, 6, 7, 8]],
                                [[1, np.nan, np.nan, np.nan], [2, 3, 4, 0], [5, 6, 7, 8]])):
            body = ''.join('{} {} {}\n'.format(x, y, rows[y][x]) for y in range(3) for x in range(4))
            ds = sr.MatrixXYZReader(self.write('p.xyz', header + body)).read()['Z']
            np.testing.assert_array_equal(np.asarray(ds), expected)

    def test_other_xyz_rejected(self):
        path = self.write('molecule.xyz', '2\nwater\nO 0 0 0\nH 0 0 1\n')
        with self.assertRaises(TypeError):
            sr.AutoReader.select(path)

    def test_iv(self):
        path = self.write(STEM + '.csv',
                          '# Data File Name: a.Z_mtrx\r\n# Location (m): -1e-09, 2e-09\r\n'
                          'Current_retrace (A),Current_trace (A),Voltage_retrace (V),Voltage_trace (V)\r\r\n'
                          '1,2,0.3,0.3\r\r\n3,4,0.4,0.4\r\r\n')
        self.check_auto(path, sr.MatrixIVReader)
        out = sr.MatrixIVReader(path).read()
        self.assertEqual(list(out), ['Current', 'Current [bwd]'])
        np.testing.assert_array_equal(np.asarray(out['Current']), [2, 4])
        np.testing.assert_array_equal(np.asarray(out['Current [bwd]']), [1, 3])
        np.testing.assert_array_equal(out['Current'].dim_0.values, [0.3, 0.4])
        meta = out['Current [bwd]'].original_metadata
        self.assertEqual((meta['X (m)'], meta['Y (m)']), (-1e-9, 2e-9))
        self.assertEqual((meta['Direction'], meta['sweep_ramp']), ('backward', 'decreasing'))
        self.assertTrue(np.isnan(meta['Setpoint (A)']))

    def test_cits(self):
        rows = ['{},{},{},{},{}'.format(y, x, 0.1 * (v + 1), 100 * y + 10 * x + v,
                                        -(100 * y + 10 * x + v))
                for y in range(2) for x in range(3) for v in range(4)]
        path = self.write(STEM + '_I(V)_mtrx.csv',
                          '# Data Dimensions (Y, X, Z): (2, 3, 4)\n# Reference image: Z1-1\n'
                          'Y_pixel,X_pixel,Voltage (V),Current_trace (A),Current_retrace (A)\n'
                          + '\n'.join(rows[:-4]) + '\n')     # last pixel missing
        self.check_auto(path, sr.MatrixCITSReader)
        out = sr.MatrixCITSReader(path).read()
        data = np.asarray(out['Current'])
        self.assertEqual(data.shape, (2, 3, 4))
        np.testing.assert_array_equal(data[1, 1], [110, 111, 112, 113])
        self.assertTrue(np.isnan(data[1, 2]).all())
        np.testing.assert_array_equal(np.asarray(out['Current [bwd]'])[1, 1], [-110, -111, -112, -113])
        self.assertTrue(np.isnan(out['Current'].original_metadata['size_nm']).all())
        self.assertEqual(out['Current'].original_metadata['Reference image'], 'Z1-1')
        np.testing.assert_array_equal(out['Current'].dim_1.values, [0, 1, 2])
        sized = sr.AutoReader(path).read(size_nm=(6, 4))['Current']
        np.testing.assert_allclose(sized.dim_1.values, [0, 2, 4])
        np.testing.assert_allclose(sized.dim_0.values, [0, 2])

    def test_flat_image(self):
        x_name, y_name = 'Default::XYScanner_3::X', 'Default::XYScanner_3::Y'
        axes = [(x_name, y_name, 'm', 4, -1e-9, 2e-9), (y_name, '', 'm', 4, -1e-9, 2e-9)]
        # 2 x 2 up scan, then the first down line (the top row)
        path = self.write('TOPO_flat', flat_bytes(axes, [1, 2, 20, 10, 3, 4, 40, 30, 5, 6, 60, 50], 16))
        self.check_auto(path, sr.MatrixFlatReader)
        out = sr.MatrixFlatReader(path).read()
        expected = {'Z 3 forward up': [[1, 2], [3, 4]], 'Z 3 backward up': [[10, 20], [30, 40]],
                    'Z 3 forward down': [[np.nan] * 2, [5, 6]],
                    'Z 3 backward down': [[np.nan] * 2, [50, 60]]}
        self.assertEqual(set(out), set(expected))
        for key, image in expected.items():
            np.testing.assert_allclose(np.asarray(out[key]), image)
            np.testing.assert_allclose(out[key].dim_1.values, [0, 2])
        meta = out['Z 3 forward up'].original_metadata
        self.assertEqual((meta['bias'], meta['scan_angle'], meta['Sample']), (0.1, 30., 'Au'))
        self.assertIs(meta['instrument_settings']['XYScanner_3']['X_Retrace']['value'], True)
        self.assertEqual(meta['channel_settings'], {'Z_3': {'Name': 'Z 3'}})

    def test_flat_curve(self):
        axes = [('Default::Spectroscopy_3::V', '', 'V', 6, 1., -1.)]
        path = self.write('IV_flat', flat_bytes(axes, [1, 2, 3, 30, 20, 10], 6, [(1e-9, 2e-9)]))
        out = sr.AutoReader(path).read()
        np.testing.assert_allclose(np.asarray(out['Z 3']), [1, 2, 3])
        np.testing.assert_allclose(np.asarray(out['Z 3 [bwd]']), [10, 20, 30])
        np.testing.assert_allclose(out['Z 3'].dim_0.values, [1, 0, -1])
        meta = out['Z 3'].original_metadata
        self.assertEqual((meta['X (m)'], meta['sweep_ramp']), (1e-9, 'decreasing'))


if __name__ == '__main__':
    unittest.main()
