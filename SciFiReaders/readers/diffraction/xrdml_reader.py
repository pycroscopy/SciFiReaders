"""
Reader for PANalytical X-ray diffraction / reflectivity files (.xrdml)

part of SciFiReaders, a pycroscopy package
"""
import warnings
import xml.etree.ElementTree as ET

import numpy as np
import sidpy as sid
from sidpy.sid import Reader

# Scan types in which the goniometer drives 2Theta and Omega together.
# The conventional abscissa for these is 2Theta.
_COUPLED_SCAN_AXES = {'gonio', '2theta-omega', 'omega-2theta'}

# Unit attribute values that mean the data are count rates, not raw counts.
_RATE_UNITS = {'counts/s', 'counts/sec', 'cps', 'counts per second'}


class XRDMLReader(Reader):
    """
    Extracts data and metadata from PANalytical X-ray Diffraction /
    Reflectivity (.xrdml) files into sidpy.Dataset objects.

    Supported content
    -----------------
    * 1D scans of any axis (2Theta-Omega / Gonio, Omega rocking curves,
      XRR, Phi, Chi, ...).
    * Every ``<scan>`` in every ``<xrdMeasurement>`` is read: the reader
      returns one dataset per scan, in file order. Repeated scans and the
      individual lines of an area map therefore come back as separate
      1D datasets (they are not stitched into a 2D map).
    * Scan axes given either as ``<startPosition>``/``<endPosition>``
      (equidistant points) or as ``<listPositions>`` (arbitrary points).
    * Intensity data stored in either ``<intensities>`` or ``<counts>``.

    Notes
    -----
    The intensity values are returned as stored in the file. Counting time
    and beam attenuation factors are **not** applied; they are stored in the
    dataset's ``original_metadata`` (``countingTime`` and
    ``beamAttenuationFactors``) so they can be applied afterwards. The
    dataset units are taken from the ``unit`` attribute of the
    ``<intensities>``/``<counts>`` tag.
    """

    def __init__(self, file_path, *args, **kwargs):
        super().__init__(file_path, *args, **kwargs)

    def can_read(self):
        """Return True if the file has a .xrdml extension."""
        return self._input_file_path.lower().endswith('.xrdml')

    def read(self, verbose=False):
        """
        Reads the .xrdml file given in file_path into a list of sidpy.Dataset
        objects.

        Parameters
        ----------
        verbose : bool, optional
            Whether or not to print debugging information.

        Returns
        -------
        datasets : list of sidpy.Dataset
            One 1D dataset per ``<scan>`` in the file.
        """
        file_path = self._input_file_path
        if not isinstance(file_path, str):
            raise TypeError('file_path should be a string!')
        if not self.can_read():
            raise ValueError('file_path must have a .xrdml extension!')

        try:
            root = ET.parse(file_path).getroot()
        except ET.ParseError as e:
            raise IOError(f"Failed to parse XML in .xrdml file: {e}") from e

        # Strip XML namespaces for simplified tag lookup
        for elem in root.iter():
            if isinstance(elem.tag, str) and '}' in elem.tag:
                elem.tag = elem.tag.split('}', 1)[1]

        file_metadata = self._extract_file_metadata(root)

        datasets = []
        for measurement, scan in self._iter_scans(root):
            metadata = dict(file_metadata)
            metadata.update(self._extract_measurement_metadata(measurement))
            metadata.update(self._extract_scan_metadata(scan))

            data_set = self._scan_to_dataset(scan, metadata, len(datasets))
            datasets.append(data_set)
            if verbose:
                print(f"Scan {len(datasets) - 1}: {data_set.title}, "
                      f"{data_set.shape[0]} points")

        if not datasets:
            raise ValueError("No <scan> elements found in .xrdml file.")
        if verbose:
            print(f"Loaded {len(datasets)} scan(s) from {file_path}")
        return datasets

    # ------------------------------------------------------------------
    # Structure traversal
    # ------------------------------------------------------------------
    @staticmethod
    def _iter_scans(root):
        """Yield (measurement element or None, scan element) pairs."""
        measurements = list(root.iter('xrdMeasurement'))
        if measurements:
            for measurement in measurements:
                for scan in measurement.findall('scan'):
                    yield measurement, scan
        else:
            for scan in root.iter('scan'):
                yield None, scan

    # ------------------------------------------------------------------
    # Metadata
    # ------------------------------------------------------------------
    @staticmethod
    def _parse_element(element):
        """
        Convert an XML element into a nested dictionary.

        Attributes become keys, element text is stored under ``'text'``, and
        each child is stored under its tag. Children that share a tag (for
        example several ``<slit>`` or ``<position>`` elements) are collected
        into a list instead of overwriting one another.
        """
        data = dict(element.attrib)
        if element.text and element.text.strip():
            data['text'] = element.text.strip()
        for child in element:
            child_data = XRDMLReader._parse_element(child)
            if child.tag in data:
                if not isinstance(data[child.tag], list):
                    data[child.tag] = [data[child.tag]]
                data[child.tag].append(child_data)
            else:
                data[child.tag] = child_data
        return data

    def _extract_file_metadata(self, root):
        """Metadata that applies to the whole file (comments, sample)."""
        metadata = {}
        comments = [entry.text for entry in root.findall('.//comment/entry')
                    if entry.text]
        if comments:
            metadata['comments'] = comments
        sample = root.find('.//sample')
        if sample is not None:
            metadata['sample'] = self._parse_element(sample)
        return metadata

    def _extract_measurement_metadata(self, measurement):
        """Wavelength, beam paths and sample offsets of one measurement."""
        metadata = {}
        if measurement is None:
            return metadata
        metadata['measurementConfig'] = dict(measurement.attrib)

        wavelength_elem = measurement.find('usedWavelength')
        if wavelength_elem is not None:
            metadata['usedWavelength'] = self._parse_element(wavelength_elem)
            k_alpha1 = wavelength_elem.find('kAlpha1')
            if k_alpha1 is not None and k_alpha1.text:
                metadata['wavelength'] = float(k_alpha1.text)
                metadata['wavelength_unit'] = k_alpha1.attrib.get('unit', '')

        for tag in ('incidentBeamPath', 'diffractedBeamPath'):
            elem = measurement.find(tag)
            if elem is not None:
                metadata[tag] = self._parse_element(elem)

        offsets = {}
        for pos in measurement.findall('sampleOffset/position'):
            axis = pos.attrib.get('axis')
            if axis and pos.text:
                offsets[axis] = {'value': float(pos.text),
                                 'unit': pos.attrib.get('unit', '')}
        if offsets:
            metadata['sampleOffsets'] = offsets
        return metadata

    def _extract_scan_metadata(self, scan):
        """Scan configuration, header, counting time and attenuation."""
        metadata = {'scanConfig': dict(scan.attrib)}
        metadata['scanAxis'] = scan.attrib.get('scanAxis', '')

        header = scan.find('header')
        if header is not None:
            metadata['scanHeader'] = self._parse_element(header)
            for key in ('startTimeStamp', 'endTimeStamp'):
                elem = header.find(key)
                if elem is not None and elem.text:
                    metadata[key] = elem.text.strip()

        data_points = scan.find('dataPoints')
        if data_points is None:
            return metadata

        for tag in ('commonCountingTime', 'countingTime'):
            elem = data_points.find(tag)
            if elem is not None and elem.text:
                values = _to_array(elem.text)
                metadata['countingTime'] = (float(values[0]) if values.size == 1
                                            else values)
                metadata['countingTime_unit'] = elem.attrib.get('unit', '')
                break

        attenuation = data_points.find('beamAttenuationFactors')
        if attenuation is not None and attenuation.text:
            metadata['beamAttenuationFactors'] = _to_array(attenuation.text)

        # Positions of every axis, including the ones held fixed in this scan
        positions = {}
        for pos in data_points.findall('positions'):
            axis = pos.attrib.get('axis')
            if not axis:
                continue
            entry = {'unit': pos.attrib.get('unit', '')}
            for tag in ('startPosition', 'endPosition', 'commonPosition'):
                elem = pos.find(tag)
                if elem is not None and elem.text:
                    entry[tag] = float(elem.text)
            positions[axis] = entry
        if positions:
            metadata['positions'] = positions
        return metadata

    # ------------------------------------------------------------------
    # Data
    # ------------------------------------------------------------------
    def _scan_to_dataset(self, scan, metadata, index):
        data_points = scan.find('dataPoints')
        if data_points is None:
            raise ValueError(f"Scan {index} has no <dataPoints> element.")

        intensities, intensity_unit = self._extract_intensities(data_points, index)
        axis_vals, axis_name, axis_unit = self._extract_axis(
            data_points, metadata.get('scanAxis', ''), len(intensities))

        scan_axis = metadata.get('scanAxis') or axis_name
        data_set = sid.Dataset.from_array(intensities, title=f"{scan_axis} scan")
        data_set.data_type = 'line_plot'
        data_set.units = intensity_unit
        data_set.quantity = ('Count rate' if intensity_unit.lower() in _RATE_UNITS
                             else 'Intensity')

        data_set.set_dimension(0, sid.Dimension(
            axis_vals, name=axis_name, units=axis_unit,
            quantity=axis_name, dimension_type='spectral'))

        metadata['scanIndex'] = index
        data_set.original_metadata = metadata
        return data_set

    @staticmethod
    def _extract_intensities(data_points, index):
        """Return (values, unit) from <intensities> or <counts>."""
        for tag in ('intensities', 'counts'):
            elem = data_points.find(tag)
            if elem is not None and elem.text and elem.text.strip():
                return _to_array(elem.text), elem.attrib.get('unit', 'counts')
        raise ValueError(f"No intensity data (<intensities> or <counts>) "
                         f"found in scan {index}.")

    @staticmethod
    def _select_positions(data_points, scan_axis):
        """Pick the <positions> block that corresponds to the scan axis."""
        blocks = [p for p in data_points.findall('positions')
                  if p.attrib.get('axis')]
        if not blocks:
            return None

        by_axis = {p.attrib['axis'].lower(): p for p in blocks}
        wanted = scan_axis.lower()
        if wanted in _COUPLED_SCAN_AXES and '2theta' in by_axis:
            return by_axis['2theta']
        if wanted in by_axis:
            return by_axis[wanted]

        # Unknown scanAxis name: use the first axis that actually moves
        for p in blocks:
            if p.find('listPositions') is not None:
                return p
            start, end = p.find('startPosition'), p.find('endPosition')
            if (start is not None and end is not None
                    and float(start.text) != float(end.text)):
                return p
        return blocks[0]

    def _extract_axis(self, data_points, scan_axis, n_points):
        """Return (values, name, unit) for the scan axis."""
        pos = self._select_positions(data_points, scan_axis)
        if pos is None:
            warnings.warn("No <positions> found; using point index as axis.")
            return np.arange(n_points, dtype=float), 'index', ''

        axis_name = pos.attrib['axis']
        axis_unit = pos.attrib.get('unit', '')

        list_elem = pos.find('listPositions')
        if list_elem is not None and list_elem.text:
            values = _to_array(list_elem.text)
            if values.size == n_points:
                return values, axis_name, axis_unit
            warnings.warn(f"<listPositions> for {axis_name} has {values.size} "
                          f"values but there are {n_points} data points; "
                          f"using point index as axis.")
            return np.arange(n_points, dtype=float), 'index', ''

        start, end = pos.find('startPosition'), pos.find('endPosition')
        if start is not None and end is not None:
            return (np.linspace(float(start.text), float(end.text), n_points),
                    axis_name, axis_unit)

        warnings.warn(f"No start/end or list positions for {axis_name}; "
                      f"using point index as axis.")
        return np.arange(n_points, dtype=float), 'index', ''


def _to_array(text):
    return np.array(text.split(), dtype=float)
