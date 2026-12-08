"""
Tests for XRDMLReader
part of SciFiReaders, a pycroscopy package

The fixtures below are small synthetic .xrdml files that follow the
PANalytical XRDML 1.5 schema. They cover the structural variants the reader
has to handle (coupled scans, rocking curves, XRR, <counts>, <listPositions>,
several scans per file).
"""
import os
import shutil
import sys
import tempfile
import unittest
import urllib.error
import urllib.request

import numpy as np
import sidpy

sys.path.append("../../../SciFiReaders/")
import SciFiReaders
from SciFiReaders import XRDMLReader

NS = 'http://www.xrdml.com/XRDMeasurement/1.5'

MEASUREMENT_HEAD = """
    <usedWavelength intended="K-Alpha 1">
      <kAlpha1 unit="Angstrom">1.5405980</kAlpha1>
      <kAlpha2 unit="Angstrom">1.5444260</kAlpha2>
      <kBeta unit="Angstrom">1.3922500</kBeta>
      <ratioKAlpha2KAlpha1>0.5000</ratioKAlpha2KAlpha1>
    </usedWavelength>
    <incidentBeamPath>
      <radius unit="mm">240.00</radius>
      <xRayTube name="Cu LFF">
        <tension unit="kV">45</tension>
        <current unit="mA">40</current>
      </xRayTube>
      <slit id="1"><height unit="mm">0.5</height></slit>
      <slit id="2"><height unit="mm">0.1</height></slit>
    </incidentBeamPath>
    <diffractedBeamPath>
      <radius unit="mm">240.00</radius>
      <detector name="PIXcel"/>
    </diffractedBeamPath>
    <sampleOffset>
      <position axis="Omega" unit="deg">0.1200</position>
    </sampleOffset>
"""


def scan_xml(scan_axis, positions, data, header_time='2025-01-15T10:00:00-05:00',
             counting_time='<commonCountingTime unit="seconds">0.50</commonCountingTime>',
             extra=''):
    return f"""
    <scan appendNumber="0" mode="Continuous" scanAxis="{scan_axis}" status="Completed">
      <header>
        <startTimeStamp>{header_time}</startTimeStamp>
        <endTimeStamp>2025-01-15T10:05:00-05:00</endTimeStamp>
        <author><name>tester</name></author>
      </header>
      <dataPoints>
        {positions}
        {counting_time}
        {extra}
        {data}
      </dataPoints>
    </scan>"""


def xrdml(scans, measurement_type='Scan'):
    return f"""<?xml version="1.0" encoding="UTF-8"?>
<xrdMeasurements xmlns="{NS}" status="Completed">
  <comment><entry>Synthetic test file</entry></comment>
  <sample type="To be analyzed"><id>S-001</id><name>test sample</name></sample>
  <xrdMeasurement measurementType="{measurement_type}" status="Completed">
    {MEASUREMENT_HEAD}
    {''.join(scans)}
  </xrdMeasurement>
</xrdMeasurements>
"""


def start_end(axis, start, end, unit='deg'):
    return (f'<positions axis="{axis}" unit="{unit}">'
            f'<startPosition>{start}</startPosition>'
            f'<endPosition>{end}</endPosition></positions>')


def common(axis, value, unit='deg'):
    return (f'<positions axis="{axis}" unit="{unit}">'
            f'<commonPosition>{value}</commonPosition></positions>')


INTENSITIES = '<intensities unit="counts">10 20 30 40 50</intensities>'

FILES = {
    # 2Theta-Omega (Gonio) scan: 2Theta 20->60, Omega 10->30
    'gonio.xrdml': xrdml([scan_xml(
        'Gonio',
        start_end('2Theta', 20.0, 60.0) + start_end('Omega', 10.0, 30.0)
        + common('Chi', 0.0) + common('Phi', 0.0),
        INTENSITIES)]),
    # Omega rocking curve: 2Theta fixed, Omega 15->17
    'rocking.xrdml': xrdml([scan_xml(
        'Omega',
        common('2Theta', 32.0) + start_end('Omega', 15.0, 17.0),
        '<intensities unit="counts">1 5 100 5 1</intensities>')]),
    # XRR: coupled 2Theta-Omega scan at low angle
    'xrr.xrdml': xrdml([scan_xml(
        '2Theta-Omega',
        start_end('Omega', 0.05, 2.05) + start_end('2Theta', 0.1, 4.1),
        '<intensities unit="counts">100000 50000 1000 200 30</intensities>',
        extra='<beamAttenuationFactors>100 10 1 1 1</beamAttenuationFactors>')],
        measurement_type='Reflectivity'),
    # Data stored in <counts>, given as count rate
    'counts.xrdml': xrdml([scan_xml(
        'Gonio',
        start_end('2Theta', 20.0, 60.0) + start_end('Omega', 10.0, 30.0),
        '<counts unit="counts/s">1.5 2.5 3.5 4.5 5.5</counts>')]),
    # Non-equidistant axis in <listPositions>
    'list.xrdml': xrdml([scan_xml(
        'Omega',
        common('2Theta', 32.0)
        + '<positions axis="Omega" unit="deg">'
          '<listPositions>15.0 15.5 15.7 16.2 17.0</listPositions></positions>',
        INTENSITIES,
        counting_time='<countingTime unit="seconds">1 1 2 2 4</countingTime>')]),
    # Two repeated scans in one file
    'multi.xrdml': xrdml([
        scan_xml('Gonio', start_end('2Theta', 20.0, 60.0)
                 + start_end('Omega', 10.0, 30.0), INTENSITIES),
        scan_xml('Gonio', start_end('2Theta', 30.0, 40.0)
                 + start_end('Omega', 15.0, 20.0),
                 '<intensities unit="counts">7 8 9</intensities>',
                 header_time='2025-01-15T11:00:00-05:00'),
    ]),
    'malformed.xrdml': '<xrdMeasurements><xrdMeasurement><scan>',
    'no_data.xrdml': xrdml([scan_xml(
        'Gonio', start_end('2Theta', 20.0, 60.0), '')]),
    'wrong_extension.xml': xrdml([scan_xml(
        'Gonio', start_end('2Theta', 20.0, 60.0), INTENSITIES)]),
}


class TestXRDMLReader(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.tmp_dir = tempfile.mkdtemp()
        cls.paths = {}
        for name, content in FILES.items():
            path = os.path.join(cls.tmp_dir, name)
            with open(path, 'w', encoding='utf-8') as f:
                f.write(content)
            cls.paths[name] = path

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp_dir, ignore_errors=True)

    def read(self, name):
        return XRDMLReader(self.paths[name]).read()

    def check_axis(self, dataset, name, unit, start, end, n_points):
        dim = dataset._axes[0]
        self.assertEqual(dim.name, name)
        self.assertEqual(dim.units, unit)
        self.assertEqual(len(dim.values), n_points)
        self.assertAlmostEqual(float(dim.values[0]), start)
        self.assertAlmostEqual(float(dim.values[-1]), end)

    # -- reader basics -------------------------------------------------
    def test_is_sidpy_reader(self):
        reader = XRDMLReader(self.paths['gonio.xrdml'])
        self.assertIsInstance(reader, sidpy.Reader)

    def test_registered_in_package(self):
        self.assertIn(XRDMLReader, SciFiReaders.readers.all_readers)
        self.assertIn('XRDMLReader', SciFiReaders.__all__)

    def test_can_read(self):
        self.assertTrue(XRDMLReader(self.paths['gonio.xrdml']).can_read())
        self.assertFalse(XRDMLReader(self.paths['wrong_extension.xml']).can_read())

    def test_auto_reader_selects_xrdml(self):
        selected, _ = SciFiReaders.AutoReader.select(self.paths['gonio.xrdml'])
        self.assertIs(selected, XRDMLReader)

    # -- scan types ----------------------------------------------------
    def test_gonio_scan_uses_2theta(self):
        datasets = self.read('gonio.xrdml')
        self.assertEqual(len(datasets), 1)
        ds = datasets[0]
        self.assertIsInstance(ds, sidpy.Dataset)
        self.check_axis(ds, '2Theta', 'deg', 20.0, 60.0, 5)
        np.testing.assert_allclose(np.array(ds), [10, 20, 30, 40, 50])
        self.assertEqual(ds.title, 'Gonio scan')
        self.assertEqual(ds.units, 'counts')
        self.assertEqual(ds.quantity, 'Intensity')

    def test_rocking_curve_uses_omega(self):
        ds = self.read('rocking.xrdml')[0]
        self.check_axis(ds, 'Omega', 'deg', 15.0, 17.0, 5)
        self.assertEqual(float(ds[2]), 100.0)
        self.assertEqual(ds.title, 'Omega scan')
        self.assertEqual(
            ds.original_metadata['positions']['2Theta']['commonPosition'], 32.0)

    def test_xrr_scan(self):
        ds = self.read('xrr.xrdml')[0]
        self.check_axis(ds, '2Theta', 'deg', 0.1, 4.1, 5)
        self.assertEqual(float(ds[0]), 100000.0)
        self.assertEqual(float(ds[-1]), 30.0)
        md = ds.original_metadata
        self.assertEqual(md['measurementConfig']['measurementType'], 'Reflectivity')
        np.testing.assert_allclose(md['beamAttenuationFactors'], [100, 10, 1, 1, 1])

    def test_counts_tag(self):
        ds = self.read('counts.xrdml')[0]
        np.testing.assert_allclose(np.array(ds), [1.5, 2.5, 3.5, 4.5, 5.5])
        self.assertEqual(ds.units, 'counts/s')
        self.assertEqual(ds.quantity, 'Count rate')
        self.check_axis(ds, '2Theta', 'deg', 20.0, 60.0, 5)

    def test_list_positions(self):
        ds = self.read('list.xrdml')[0]
        np.testing.assert_allclose(ds._axes[0].values,
                                   [15.0, 15.5, 15.7, 16.2, 17.0])
        self.assertEqual(ds._axes[0].name, 'Omega')
        np.testing.assert_allclose(ds.original_metadata['countingTime'],
                                   [1, 1, 2, 2, 4])

    def test_multiple_scans(self):
        datasets = self.read('multi.xrdml')
        self.assertEqual(len(datasets), 2)
        self.check_axis(datasets[0], '2Theta', 'deg', 20.0, 60.0, 5)
        self.check_axis(datasets[1], '2Theta', 'deg', 30.0, 40.0, 3)
        self.assertEqual(datasets[1].original_metadata['scanIndex'], 1)
        self.assertEqual(datasets[1].original_metadata['startTimeStamp'],
                         '2025-01-15T11:00:00-05:00')

    # -- metadata ------------------------------------------------------
    def test_key_metadata(self):
        md = self.read('gonio.xrdml')[0].original_metadata
        self.assertAlmostEqual(md['wavelength'], 1.540598)
        self.assertEqual(md['wavelength_unit'], 'Angstrom')
        self.assertEqual(md['usedWavelength']['kAlpha2']['text'], '1.5444260')
        self.assertEqual(md['scanAxis'], 'Gonio')
        self.assertEqual(md['scanConfig']['scanAxis'], 'Gonio')
        self.assertEqual(md['startTimeStamp'], '2025-01-15T10:00:00-05:00')
        self.assertEqual(md['countingTime'], 0.5)
        self.assertEqual(md['countingTime_unit'], 'seconds')
        self.assertEqual(md['sampleOffsets']['Omega']['value'], 0.12)
        self.assertEqual(md['sample']['id']['text'], 'S-001')
        self.assertEqual(md['comments'], ['Synthetic test file'])

    def test_repeated_tags_are_kept(self):
        md = self.read('gonio.xrdml')[0].original_metadata
        slits = md['incidentBeamPath']['slit']
        self.assertIsInstance(slits, list)
        self.assertEqual([s['id'] for s in slits], ['1', '2'])
        self.assertEqual(slits[1]['height']['text'], '0.1')

    # -- error cases ---------------------------------------------------
    def test_wrong_extension(self):
        with self.assertRaises(ValueError):
            self.read('wrong_extension.xml')

    def test_path_not_string(self):
        with self.assertRaises(TypeError):
            XRDMLReader(12345)

    def test_missing_file(self):
        with self.assertRaises(FileNotFoundError):
            XRDMLReader(os.path.join(self.tmp_dir, 'nope.xrdml'))

    def test_malformed_xml(self):
        with self.assertRaises(IOError):
            self.read('malformed.xrdml')

    def test_no_intensity_data(self):
        with self.assertRaises(ValueError):
            self.read('no_data.xrdml')


DATA_URL = ('https://raw.githubusercontent.com/pycroscopy/SciFiDatasets/'
            'main/data/diffraction/xrd/')

# Real PANalytical X'Pert PRO files (AlN film on oxidised Si, Cu K-alpha).
# file name -> expected values
REAL_FILES = {
    'XRDMLReader_AlN_2ThetaOmega.xrdml': dict(
        title='2Theta-Omega scan', axis='2Theta', start=35.01, end=69.99,
        n_points=1750, values={0: 7.0, 1: 6.0, 875: 3.0, -1: 22.0},
        start_time='2026-08-10T12:03:31-04:00'),
    'XRDMLReader_AlN_RockingCurve.xrdml': dict(
        title='Omega scan', axis='Omega', start=15.005, end=20.995,
        n_points=600, values={0: 45.0, 1: 51.0, 300: 655.0, -1: 28.0},
        start_time='2026-08-10T12:35:26-04:00'),
    'XRDMLReader_AlN_XRR.xrdml': dict(
        title='2Theta-Omega scan', axis='2Theta', start=0.0025, end=1.9975,
        n_points=400, values={0: 529072.0, 1: 585902.0, 200: 4090.0, -1: 233.0},
        start_time='2026-08-10T11:30:37-04:00'),
}


class TestXRDMLReaderRealFiles(unittest.TestCase):
    """Checks against real instrument files hosted on SciFiDatasets."""

    downloaded = []

    @classmethod
    def setUpClass(cls):
        for name in REAL_FILES:
            if os.path.exists(name):
                continue
            try:
                urllib.request.urlretrieve(DATA_URL + name, name)
            except (urllib.error.HTTPError, urllib.error.URLError) as exc:
                raise unittest.SkipTest(
                    f"Test file unavailable from {DATA_URL + name}: {exc}") from exc
            cls.downloaded.append(name)

    @classmethod
    def tearDownClass(cls):
        for name in cls.downloaded:
            if os.path.exists(name):
                os.remove(name)

    def test_real_files(self):
        for name, exp in REAL_FILES.items():
            with self.subTest(file=name):
                datasets = XRDMLReader(name).read()
                self.assertEqual(len(datasets), 1)
                ds = datasets[0]
                self.assertEqual(ds.title, exp['title'])
                self.assertEqual(ds.units, 'counts')

                dim = ds._axes[0]
                self.assertEqual(dim.name, exp['axis'])
                self.assertEqual(dim.units, 'deg')
                self.assertEqual(len(dim.values), exp['n_points'])
                self.assertAlmostEqual(float(dim.values[0]), exp['start'])
                self.assertAlmostEqual(float(dim.values[-1]), exp['end'])

                data = np.array(ds)
                self.assertEqual(data.shape, (exp['n_points'],))
                for index, value in exp['values'].items():
                    self.assertEqual(data[index], value)

                md = ds.original_metadata
                self.assertAlmostEqual(md['wavelength'], 1.540598)
                self.assertEqual(md['startTimeStamp'], exp['start_time'])
                self.assertEqual(md['countingTime'], 1.0)

    def test_auto_reader(self):
        for name in REAL_FILES:
            with self.subTest(file=name):
                selected, _ = SciFiReaders.AutoReader.select(name)
                self.assertIs(selected, XRDMLReader)


if __name__ == '__main__':
    unittest.main()
