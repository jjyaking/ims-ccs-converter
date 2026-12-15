# Author: jjyaking
"""IMS-MS data extraction and CCS calibration utilities.

Calibration dataframe: dt (ms), m/z (Th), z (positive charge), ccs N2
(nm²). Power/blend converters return nitrogen CCS in Å². Linear additionally
uses the selected ccs N2 or ccs he column (nm²) and returns CCS in Å². Other metadata columns
are retained. Importing this module performs no file I/O.

Background references:

* Power law: "Structural analysis of synthetic opioids using travelling wave
  ion mobility-mass spectrometry (TWIM-MS)." Anal. Methods (2025), 17 (38),
  7692–7703. https://doi.org/10.1039/d4ay02263g
* Blend theory: "An Improved Calibration Approach for Traveling Wave Ion
  Mobility Spectrometry." Anal. Chem. (2021), 93, 3542–3550.
  https://doi.org/10.1021/acs.analchem.0c04948
* Linear (Supporting Information, Figure S1): Jordan et al., "Temperature
  Induced Unfolding and Compaction of Cytochrome c in the Same Aqueous
  Solutions." J. Am. Chem. Soc. (2025), 147, 3412–3420.
  https://doi.org/10.1021/jacs.4c14267

The built-in empirical N2-to-He conversion has no verified primary citation;
see ccs_n2_he for its units and scope.
"""

import numpy as np
import pandas as pd
import re
from scipy.optimize import least_squares, OptimizeResult
from scipy.interpolate import interp1d
from scipy import constants
import os
from pathlib import Path
from types import SimpleNamespace
from dataclasses import dataclass
import struct

def filedf(glist): 
    t2 = []
    for k in glist:
        t2.append(k.split('/')[-1])
    fdf = pd.DataFrame(t2,columns=['name'])
    fdf['file'] = glist
    fdf['path'] = [os.path.dirname(v) for v in fdf['file']]
    return(fdf)

"""
# raw file and mzml file section
"""
# Direct NumPy RAW decoder.
# NumPy binary decoding: validated SYNAPT-G2 three-array IND / uncompressed CDT,
# 22-byte IDX (flags 0x60), 8-byte DAT and HEADER T0/T1 calibration only.
# No OpenReadout, vendor DLL, mzML conversion or additional lock-mass correction.
# DAT bit layout reference:
# https://github.com/openreadout/openreadout/blob/main/crates/openreadout-waters/src/layout.rs

@dataclass
class RawIMS:
    """Flat numeric arrays; offsets delimit scan-major, then bin-major spectra.

    mz[offsets[k]:offsets[k+1]] is bin spectrum k. Empty bins have equal offsets.
    dt_ms has shape (n_scans, n_bins); rt_s has shape (n_scans,).
    profile_* stores the drift-summed DAT spectra, including zero flanks.
    point_flags preserves the CDT byte for each point, aligned with mz and
    intensity. Observed values 0x00 and 0xFF are retained without assigning a
    physical meaning or changing intensities. None is allowed for legacy callers.
    """
    mz: np.ndarray
    intensity: np.ndarray
    offsets: np.ndarray
    dt_ms: np.ndarray
    rt_s: np.ndarray
    profile_mz: np.ndarray
    profile_intensity: np.ndarray
    profile_offsets: np.ndarray
    point_flags: np.ndarray = None


@dataclass
class RawMS:
    """MS-only RAW profile scans in flat arrays with scan offsets."""
    mz: np.ndarray
    intensity: np.ndarray
    offsets: np.ndarray


def _raw_index(ind, cdt_size):
    """36-byte header + (3 lengths, bin RTs, bin counts, unknown zeros)."""
    if len(ind) < 36:
        raise ValueError("Truncated IND header")
    bins = struct.unpack_from("<I", ind, 4)[0]
    if not 0 < bins <= 4096:
        raise ValueError("Invalid drift-bin count")
    block = 12 + 12 * bins
    if (len(ind) - 36) % block:
        raise ValueError("Not the supported three-array IND layout")
    rows = np.frombuffer(ind, dtype="<u4", offset=36).reshape(-1, 3 + 3 * bins)
    if not len(rows):
        raise ValueError("Empty drift index")
    counts = rows[:, 3 + bins:3 + 2 * bins]
    totals = counts.sum(axis=1, dtype=np.uint64)
    expected = np.column_stack((4 * totals, 4 * totals, totals))
    if not np.array_equal(rows[:, :3], expected):
        raise ValueError("Not uncompressed uint32 TOF/intensity + byte flags")
    if np.any(rows[:, 3 + 2 * bins:]):
        raise ValueError("Unknown IND array is nonzero; refusing to guess")
    if int(expected.sum()) != cdt_size:
        raise ValueError("IND section lengths do not exactly tile CDT")
    rt = rows[:, 3:3 + bins].copy().view("<f4")
    if not np.isfinite(rt).all() or not np.all(rt == rt[:, :1]):
        raise ValueError("Inconsistent retention times within a scan")
    return bins, rows, rt[:, 0]


def _raw_pusher_hz(sts, scan_count):
    if len(sts) < 32:
        raise ValueError("Truncated STS header")
    header, _, stride, fields = struct.unpack_from("<4H", sts)
    if (stride == 0 or header < 32 + fields * 48 or header > len(sts)
            or len(sts) - header != stride * scan_count):
        raise ValueError("STS record count/layout does not match IND scans")
    desc_dtype = np.dtype(dict(names=['kind', 'offset', 'name'],
                               formats=['<u2', '<u2', 'S32'],
                               offsets=[2, 4, 6], itemsize=48))
    desc = np.frombuffer(sts, desc_dtype, count=fields, offset=32)
    # Descriptor strings contain bytes after their first NUL terminator.
    matches = np.flatnonzero(np.fromiter(
        (name.split(b'\0')[0].strip().lower() == b'pusher frequency' for name in desc['name']),
        dtype=bool, count=fields))
    if matches.size != 1:
        raise ValueError("Missing/ambiguous Pusher Frequency field")
    field = desc[matches[0]]
    dtype = {0: 'u1', 1: '<i2', 2: '<i4', 3: '<f4'}.get(int(field['kind']))
    offset = int(field['offset'])
    if dtype is None or offset + np.dtype(dtype).itemsize > stride:
        raise ValueError("Unsupported Pusher Frequency field")
    # One strided view reads the field from all scan records, without a scan loop.
    hz = np.ndarray((scan_count,), dtype=dtype, buffer=sts,
                    offset=header + offset, strides=(stride,)).astype(float)
    if not np.isfinite(hz).all() or np.any(hz <= 0):
        raise ValueError("Missing/invalid Pusher Frequency; cannot derive ms")
    return hz


def _raw_decode_dat8(words):
    """Vectorized decode of packed 64-bit (mass, intensity) values."""
    mass = np.ldexp(((words >> 28) & 0x7FFFFFFF).astype(float),
                    ((words >> 59) & 31).astype(np.int32) - 31)
    intensity = np.ldexp((words & 0x1FFFFF).astype(float),
                         ((words >> 22) & 63).astype(np.int32) - 21)
    return mass, intensity


def _raw_calibrate(mass, header, function):
    match = re.findall(rf'^\$\$\s*Cal Function {function}:\s*([^\r\n]+)', header, re.M)
    if len(match) != 1:
        raise ValueError("Missing/ambiguous mass calibration")
    parts = match[0].strip().split(',')
    kind = parts[-1].strip()
    coefficients = np.asarray(parts[:-1], dtype=float)
    if kind not in ('T0', 'T1') or not coefficients.size or not np.isfinite(coefficients).all():
        raise ValueError("Unsupported mass calibration")
    x = np.sqrt(mass) if kind == 'T1' else mass
    result = np.polynomial.polynomial.polyval(x, coefficients)
    if kind == 'T1':
        result = result ** 2
    if not np.isfinite(result).all() or np.any(result < 0):
        raise ValueError("Invalid calibrated m/z values")
    return result


def _raw_read_dat(files, stem, function, rt_s=None):
    idx_bytes = files[stem + '.idx'].read_bytes()
    # Deliberately support only the validated 22-byte IDX, flags 0x60 variant.
    if not idx_bytes or len(idx_bytes) % 22:
        raise ValueError("IDX must contain complete 22-byte scan records")
    if rt_s is not None and len(idx_bytes) != 22 * rt_s.size:
        raise ValueError("IDX must have one 22-byte record per IND scan")
    dtype = np.dtype(dict(names=['offset', 'word', 'rt_min'],
                          formats=['<u4', '<u4', '<f4'],
                          offsets=[0, 4, 12], itemsize=22))
    idx = np.frombuffer(idx_bytes, dtype)
    if np.any((idx['word'] >> 22) != 0x60):
        raise ValueError("Unsupported IDX flags (expected validated profile flags 0x60)")
    counts = (idx['word'] & 0x3FFFFF).astype(np.int64)
    offsets = np.r_[0, np.cumsum(counts)]
    if not np.array_equal(idx['offset'], offsets[:-1] * 8):
        raise ValueError("IDX offsets do not describe contiguous 8-byte DAT points")
    if files[stem + '.dat'].stat().st_size != int(offsets[-1]) * 8:
        raise ValueError("DAT size does not agree with IDX")
    if rt_s is not None and not np.allclose(idx['rt_min'].astype(float) * 60, rt_s, rtol=1e-6, atol=1e-5):
        raise ValueError("IDX/IND retention time mismatch")
    mass, intensity = _raw_decode_dat8(np.fromfile(files[stem + '.dat'], dtype='<u8'))
    mass = _raw_calibrate(mass, files['_header.txt'].read_text(encoding='latin1'), function)
    return mass, intensity, offsets


def read_raw_ms(raw_path, function=1, progress_callback=None):
    """Read the supported 22-byte IDX / 8-byte profile DAT layout without IMS.

    No IND, CDT, STS or drift-time metadata is needed. This is also available
    explicitly for reading a drift-summed spectrum from an IMS acquisition.
    """
    if not Path(raw_path).is_dir():
        raise ValueError('A Waters .raw acquisition must be a directory.')
    files = {p.name.lower(): p for p in Path(raw_path).iterdir() if p.is_file()}
    stem = f'_func{function:03}'
    missing = {stem + '.idx', stem + '.dat', '_header.txt'} - files.keys()
    if missing:
        raise ValueError('RAW acquisition is missing required MS files: ' + ', '.join(sorted(missing)))
    mz, intensity, offsets = _raw_read_dat(files, stem, function)
    if not mz.size:
        raise ValueError('No mass data were found in the RAW acquisition.')
    if progress_callback is not None:
        progress_callback(offsets.size - 1)
    return RawMS(mz, intensity, offsets)


def read_raw_ims(raw_path, function=1, progress_callback=None):
    """Read RAW into flat NumPy arrays. All bins, including empty ones, retained.

    Only one loop over scans is needed for variable-sized CDT sections and
    per-scan DAT validation. There are no Python loops/objects per bin or point.
    Only the verified uncompressed three-array IND / profile DAT variant is
    supported. Other variants fail instead of falling back to another reader.
    CDT flags 0x00 and 0xFF are preserved; all scans must still reproduce DAT.
    """
    if not Path(raw_path).is_dir():
        raise ValueError('A Waters .raw acquisition must be a directory.')
    files = {p.name.lower(): p for p in Path(raw_path).iterdir() if p.is_file()}
    stem = f'_func{function:03}'
    required = {stem + ext for ext in ('.ind', '.cdt', '.idx', '.dat', '.sts')}
    required.update(('_header.txt', '_extern.inf'))
    missing = required - files.keys()
    if missing:
        raise ValueError('RAW acquisition is missing required files: ' + ', '.join(sorted(missing)))
    bins, rows, rt = _raw_index(files[stem + '.ind'].read_bytes(), files[stem + '.cdt'].stat().st_size)
    extern = files['_extern.inf'].read_text(encoding='latin1')
    if re.search(r'UseSONARMode\s+TRUE', extern, re.I):
        raise ValueError("SONAR bins are not ion-mobility drift bins")
    pushes = re.findall(r'^\s*ADC Pushes Per IMS Increment\s+(\d+)\s*$', extern, re.M)
    if len(set(pushes)) != 1 or int(pushes[0]) <= 0:
        raise ValueError("Missing/ambiguous ADC Pushes Per IMS Increment")
    hz = _raw_pusher_hz(files[stem + '.sts'].read_bytes(), len(rows))
    dt = (int(pushes[0]) * 1000.0 / hz[:, None]) * np.arange(bins)
    pmz, pint, poff = _raw_read_dat(files, stem, function, rt)

    counts = rows[:, 3 + bins:3 + 2 * bins].astype(np.int64)
    offsets = np.r_[0, np.cumsum(counts.ravel())]
    scan_offsets = offsets[::bins]
    masses = np.empty(offsets[-1], dtype=float)
    intensities = np.empty(offsets[-1], dtype=np.uint32)
    point_flags = np.empty(offsets[-1], dtype=np.uint8)
    with files[stem + '.cdt'].open('rb') as cdt:
        for j in range(len(rows)):
            lo, hi = scan_offsets[j:j + 2]
            n = int(hi - lo)
            data = cdt.read(n * 9)
            if len(data) != n * 9:
                raise ValueError(f"Scan {j + 1}: truncated CDT")
            tof = np.frombuffer(data, '<u4', count=n)
            intensity = np.frombuffer(data, '<u4', count=n, offset=n * 4)
            flags = np.frombuffer(data, 'u1', count=n, offset=n * 8)
            unsupported = (flags != 0x00) & (flags != 0xFF)
            if np.any(unsupported):
                values = ', '.join(f'0x{value:02X}' for value in np.unique(flags[unsupported]))
                raise ValueError(f"Scan {j + 1}: unsupported CDT point flags: {values}")
            # 0xFF occurs in the supported uncompressed layout. Its physical
            # meaning is unverified, but stored intensities including flagged
            # points reproduce DAT exactly in the validated acquisitions.
            # Preserve the bytes and retain the per-scan DAT check below.
            # Permit TOF resets only at bin boundaries, including repeated empty bins.
            boundary = np.zeros(max(n - 1, 0), dtype=bool)
            ends = np.cumsum(counts[j])
            boundary[ends[(ends > 0) & (ends < n)] - 1] = True
            if np.any((np.diff(tof.astype(np.int64)) <= 0) & ~boundary):
                raise ValueError(f"Scan {j + 1}: TOF order within a bin is invalid")
            _, inverse = np.unique(tof, return_inverse=True)
            sums = np.bincount(inverse, weights=intensity)
            x, y = pmz[poff[j]:poff[j + 1]], pint[poff[j]:poff[j + 1]]
            if np.any(np.diff(x) <= 0):
                raise ValueError(f"Scan {j + 1}: DAT m/z is not strictly increasing")
            nonzero = y != 0
            if not np.array_equal(sums, y[nonzero]):
                raise ValueError(f"Scan {j + 1}: drift bins do not reproduce DAT intensity")
            masses[lo:hi] = x[nonzero][inverse]
            intensities[lo:hi] = intensity
            point_flags[lo:hi] = flags
            if progress_callback is not None and (j == 0 or (j + 1) % 10 == 0 or j + 1 == len(rows)):
                progress_callback((j + 1) * bins)
    return RawIMS(masses, intensities, offsets, dt, rt.astype(float), pmz, pint, poff,
                  point_flags=point_flags)


def _profile_axis(low, high, step, origin):
    """Keep a DT-selected peak on the same mass grid when cropping the view."""
    if origin is None or low == origin:
        return np.arange(low, high, step)
    first = np.ceil((low - origin) / step)
    stop = np.ceil((high - origin) / step)
    if stop <= first:
        return np.array([low], dtype=float)
    return origin + np.arange(first, stop) * step


def process_raw_ims(data, mz_range, dt_range=None, *, grid_origin=None):
    """Return two numeric arrays: IMS [dt_ms, mean I], MS [m/z, summed I].

    A mask + cumulative sum computes every bin's signal in one batch, correctly
    retaining empty bins. Only profile resampling loops over acquisition scans.
    """
    low, high, step = mz_range
    if not np.isfinite([low, high, step]).all() or low < 0 or low >= high or step <= 0:
        raise ValueError("mz_range must be [low, high, positive step]")
    if (high - low) / step > 2_000_000:
        raise ValueError('Mass range is too large for the selected mass step.')
    selected = (data.mz >= low) & (data.mz <= high)
    prefix = np.r_[0., np.cumsum(np.where(selected, data.intensity, 0), dtype=float)]
    signal = np.diff(prefix[data.offsets])
    times, groups, repeats = np.unique(data.dt_ms.ravel(), return_inverse=True, return_counts=True)
    ims = np.column_stack((times, np.bincount(groups, weights=signal) / repeats))
    axis = _profile_axis(low, high, step, grid_origin)
    total = np.zeros_like(axis)
    # Each scan's DT bins are ordered and contiguous in the CDT arrays.
    if dt_range is not None:
        start, stop = dt_range
        starts = np.sum(data.dt_ms < start, axis=1)
        stops = np.sum(data.dt_ms <= stop, axis=1)
        scan_idx = np.arange(data.rt_s.size) * data.dt_ms.shape[1]
        first = data.offsets[scan_idx + starts]
        last = data.offsets[scan_idx + stops]
    # DAT includes zero flanks; sparse CDT points must not be interpolated over gaps.
    for j in range(data.rt_s.size):
        lo, hi = data.profile_offsets[j:j + 2]
        mz = data.profile_mz[lo:hi]
        intensity = data.profile_intensity[lo:hi]
        if dt_range is not None:
            if first[j] == last[j]:
                continue
            # The RAW reader maps each CDT point to an exact DAT mass. Rebuild
            # the profile on that grid, leaving all unselected points at zero.
            points = slice(first[j], last[j])
            indices = np.searchsorted(mz, data.mz[points])
            intensity = np.bincount(indices, weights=data.intensity[points], minlength=mz.size)
            # Limit interpolation to the signal and its adjacent zero flanks.
            left = max(0, indices.min() - 1)
            right = min(mz.size - 1, indices.max() + 1)
            start = np.searchsorted(axis, mz[left])
            stop = np.searchsorted(axis, mz[right], side='right')
            total[start:stop] += np.interp(axis[start:stop], mz, intensity)
        elif mz.size >= 2:
            total += np.interp(axis, mz, intensity, left=0, right=0)
    return ims, np.column_stack((axis, total))


def read_mzml(ms_file, progress_callback=None):
    """
    Read mzML spectra with ion-mobility drift times.

    Returns
    -------
    dt : ndarray
        Drift time of each spectrum
    mz_list : list of ndarray
        m/z array of each spectrum
    int_list : list of ndarray
        intensity array of each spectrum
    """

    from pyteomics import mzml

    dt = []
    mz_list = []
    int_list = []

    with mzml.MzML(ms_file, use_index=False) as reader:

        for count, spectrum in enumerate(reader, 1):
            if progress_callback is not None and (count == 1 or count % 100 == 0):
                progress_callback(count)

            scan = spectrum.get(
                "scanList", {}
            ).get(
                "scan", [{}]
            )[0]

            drift_time = scan.get("ion mobility drift time")

            if drift_time is None:
                continue

            mz = spectrum.get("m/z array", np.array([]))
            intensity = spectrum.get("intensity array", np.array([]))

            if len(mz) == 0:
                continue

            dt.append(float(drift_time))
            mz_list.append(mz)
            int_list.append(intensity)

    if not dt:
        raise ValueError('No spectra with ion mobility drift time were found in the mzML file.')
    return np.asarray(dt), mz_list, int_list

def process_raw_ms(data, mz_range):
    """Sum MS-only scans on a common axis, without inventing drift times.

    Profile scans are interpolated, retaining isolated points. Only variable-size
    spectra are iterated in Python; data and per-scan calculations use NumPy.
    """
    low, high, step = map(float, mz_range)
    if not np.all(np.isfinite([low, high, step])) or not (0 <= low < high and step > 0):
        raise ValueError('Use a nonnegative lower m/z, a larger upper m/z, and a positive mass step.')
    if (high - low) / step > 2_000_000:
        raise ValueError('Mass range is too large for the selected mass step.')
    if (data.mz.ndim != 1 or data.mz.shape != data.intensity.shape
            or not np.isfinite(data.mz).all() or not np.isfinite(data.intensity).all()
            or np.any(data.mz < 0)):
        raise ValueError('Mass/intensity arrays must match and be finite, with nonnegative m/z.')
    axis = np.arange(low, high, step, dtype=float)
    total = np.zeros_like(axis)
    selected_points = 0
    for start, end in zip(data.offsets[:-1], data.offsets[1:]):
        mz, intensity = data.mz[start:end], data.intensity[start:end]
        if not mz.size:
            continue
        selected = (mz >= low) & (mz <= high)
        selected_points += np.count_nonzero(selected)
        if mz.size == 1:
            bins = np.clip(np.rint((mz[selected] - low) / step).astype(np.int64), 0, axis.size - 1)
            total += np.bincount(bins, weights=intensity[selected], minlength=axis.size)
        else:
            if np.any(np.diff(mz) <= 0):
                raise ValueError('Profile m/z values must be strictly increasing within each scan.')
            total += np.interp(axis, mz, intensity, left=0, right=0)
    if selected_points == 0:
        raise ValueError('No mass data fall within the selected m/z range.')
    return np.column_stack((axis, total))


def process_mzml_imsms(
        dt_raw,
        mz_raw,
        int_raw,
        mz_range=None,
        dt_range=None,
        *,
        grid_origin=None
        ):

    if not len(dt_raw) or not (len(dt_raw) == len(mz_raw) == len(int_raw)):
        raise ValueError('Drift times, mass arrays and intensity arrays must have matching nonzero lengths.')
    if not np.all(np.isfinite(dt_raw)):
        raise ValueError('Drift times must be finite.')
    if mz_range is None:
        mz_min = min(x.min() for x in mz_raw)
        mz_max = max(x.max() for x in mz_raw)
        dmz=0.01
    else:
        mz_min, mz_max, dmz= mz_range

    if not np.all(np.isfinite([mz_min, mz_max, dmz])) or not (0 <= mz_min < mz_max and dmz > 0):
        raise ValueError('Use a nonnegative lower m/z, a larger upper m/z, and a positive mass step.')
    if (mz_max - mz_min) / dmz > 2_000_000:
        raise ValueError('Mass range is too large for the selected mass step.')
    # common profile mass axis
    mz_axis = _profile_axis(mz_min, mz_max, dmz, grid_origin)

    ims_intensity = []
    ms_intensity = np.zeros_like(mz_axis)

    selected_points = 0
    for dt, mz, intensity in zip(dt_raw, mz_raw, int_raw):
        mz, intensity = np.asarray(mz), np.asarray(intensity)
        if mz.ndim != 1 or mz.shape != intensity.shape:
            raise ValueError('Each spectrum needs matching one-dimensional mass and intensity arrays.')
        if not np.all(np.isfinite(mz)) or not np.all(np.isfinite(intensity)):
            raise ValueError('Mass and intensity arrays must be finite.')
        order = np.argsort(mz)
        mz, intensity = mz[order], intensity[order]

        mask = (mz >= mz_min) & (mz <= mz_max)

        mz_sel = mz[mask]
        int_sel = intensity[mask]
        selected_points += len(mz_sel)

        # IMS
        ims_intensity.append(int_sel.sum())

        # Keep all times in the upper trace, but sum only selected spectra below.
        if dt_range is not None:
            if not dt_range[0] <= dt <= dt_range[1]:
                continue
            # Include flanking profile points for interpolation at window edges.
            if mz.size >= 2:
                mz_sel, int_sel = mz, intensity

        # MS: resample this profile spectrum to common axis
        if len(mz_sel) >= 2:
            ms_intensity += np.interp(
                mz_axis,
                mz_sel,
                int_sel,
                left=0,
                right=0
            )
        elif len(mz_sel) == 1:
            # Preserve isolated centroid peaks instead of silently dropping them.
            ms_intensity[np.argmin(np.abs(mz_axis - mz_sel[0]))] += int_sel[0]

    if selected_points == 0:
        raise ValueError('No mass data fall within the selected m/z range.')

    # IMS
    ims = pd.DataFrame({
        'dt': dt_raw,
        'intensity': ims_intensity
    })

    if len(ims) > 1:
        dt_interval = np.median(np.diff(ims['dt'].to_numpy()))
        print(f"Drift time interval: "f"{dt_interval:.6f} ms ")

    ims = (
        ims.groupby('dt', as_index=False)
           .agg(intensity=('intensity', 'mean'))
           .sort_values('dt')
    )

    # MS
    ms = pd.DataFrame({
        'mz': mz_axis,
        'intensity': ms_intensity
    })

    return ims, ms


"""
# Blend theory method functions:
"""

cal_mu_kg= lambda M1,M2: M1*M2/(M1+M2)*u   # in kg
ccs_to_mob = lambda x,z,mu,inst: (3*z*e)/(16*inst.P_ims*x)*np.sqrt(2*np.pi*kb*inst.T_ims/mu)     # K in m^2/(V s), x in m^2
mob_to_alpha = lambda x,mz,inst: 2*np.pi*inst.w_v/inst.lam*x*mz*u/e

# Session default for V0 / applied wave height. See README for the G2 model estimate.
SYNAPT_G2_VOLTAGE_FACTOR = 0.414


def _validate_voltage_factor(voltage_factor):
    if (isinstance(voltage_factor, (bool, np.bool_)) or
            not isinstance(voltage_factor, (int, float, np.integer, np.floating)) or
            not np.isfinite(voltage_factor) or voltage_factor <= 0):
        raise ValueError('Voltage factor must be a positive finite number.')


def wave_amplitude(w_height, voltage_factor=SYNAPT_G2_VOLTAGE_FACTOR):
    """Estimate on-axis V0 (V) from the applied IMS wave height (V)."""
    _validate_voltage_factor(voltage_factor)
    return w_height * voltage_factor


def mob_to_gamma(x, inst):
    """Dimensionless Blend gamma with an optional session voltage factor."""
    v0 = wave_amplitude(inst.w_height, getattr(inst, 'voltage_factor', SYNAPT_G2_VOLTAGE_FACTOR))
    return 2 * np.pi * v0 / (inst.w_v * inst.lam) * x


td_to_tc = lambda x,mz,inst: x -  inst.C_EDC/ 1000 * np.sqrt(mz)
tc_to_td = lambda tc,mz,inst: tc + inst.C_EDC / 1000 * np.sqrt(mz)
tc_to_v = lambda tc,t0,inst: inst.L_ims*1000/(tc-t0)    # tc in ms 
v_to_tc = lambda v,t0,inst: inst.L_ims*1000/v+t0


def normal_minmax(t1):
    values = np.asarray(t1, dtype=float)
    if values.size == 0 or not np.all(np.isfinite(values)):
        raise ValueError('Intensity must be a nonempty finite array.')
    span = np.ptp(values)
    return (values - values.min()) / span if span else np.zeros_like(values)

def v_alpha6(alpha, gamma,inst):
    with np.errstate(invalid='ignore'):
        w0 = np.sqrt(1 - gamma**2)
    a2 = alpha**2
    term2=a2*w0**2
    term4=a2**2*w0**2*(2+3*w0-6*w0**2)
    term6=a2**3*w0**2/8*(49+ 81*w0- 205*w0**2- 341*w0**3+ 424*w0**4)
    return inst.w_v*(1-w0)*(1-term2-term4-term6)

def v_gamma6(alpha, gamma,inst):
    a2 = alpha**2
    term2 = gamma**2/2
    term4 = gamma**4/8*((1+10*a2+15*a2**2)/((1+a2)**2*(1+4*a2)))
    term6 = gamma**6/16*((1+23*a2+234*a2**2+1171*a2**3+2291*a2**4+1620*a2**5)/((1 + a2)**4*(1+4*a2)**2*(1+9*a2)))
    return inst.w_v/(1 + a2)*(term2+term4+term6)

def v_blend(alpha, gamma,inst):
    va = v_alpha6(alpha, gamma,inst)
    vg = v_gamma6(alpha, gamma,inst)
    wa = gamma**12 / (gamma**12 + alpha**8)
    wg = alpha**8 / (gamma**12 + alpha**8)
    return (wa*va+wg*vg)

def v_model(alpha, gamma, a, g,inst):
    return v_blend(a*alpha, g*gamma,inst)

def ccs_to_v(ccs, mz, z, a,g,inst, d=0.0):
    """
    Pls convert all parameters to SI units to construct a dimensionless model. 
    """
    charge = np.asarray(z, dtype=float)
    if np.any(~np.isfinite(charge)) or np.any(charge <= 0):
        raise ValueError('Radial correction requires positive finite charge states.')
    mu = cal_mu_kg(mz*z, inst.m_n2)
    K = ccs_to_mob(ccs*1e-20,z,mu,inst)   # K in m^2/(V s), CCS in (\AA)^2
    alpha = mob_to_alpha(K, mz,inst)
    gamma = mob_to_gamma(K,inst)

    # Charge-state convention: z is dimensionless, d is fitted in this convention.
    # d=0 recovers the original Blend velocity exactly.
    return np.exp(d / np.sqrt(charge)) * v_model(alpha,gamma,a,g,inst)

def residual_blend(p, td, ccs, mz, z, inst):
    """Corrected-time residuals (ms) with fixed or fitted alpha scaling."""
    a0, g, t0, d = (1.0, *p) if len(p) == 3 else p
    velocity = ccs_to_v(ccs, mz, z, a0, g, inst, d=d)
    return v_to_tc(velocity, t0, inst) - td_to_tc(td, mz, inst)


def _residual_blend_free(p, *args):
    # Only even powers of a0 occur. Optimize its square so the derivative
    # stays informative at zero and the sign does not give duplicate fits.
    return residual_blend((np.sqrt(p[0]), *p[1:]), *args)


"""
# Power law functions
"""
tc_ccs_model= lambda x,a,b,mu,z:a*x**b*z/np.sqrt(mu) 
cal_mu_da= lambda M1,M2: M1*M2/(M1+M2)

def power_law_model(x, a, b,inst):
    """
    Power-law calibration model:
    td, mz, z -> omega
    """
    td, mz, z = x
    M = z * mz
    mu = cal_mu_da(M, inst.m_n2)
    tc = td_to_tc(td, mz,inst)
    
    return tc_ccs_model(tc, a, b, mu, z)

def residual_power(p, td, ccs, mz, z,inst):
    """
    Residual for least-squares fitting.
    """
    a, b = p
    ccs_calc = power_law_model((td, mz, z),a, b,inst)
    return ccs_calc - ccs


def linear_model(td, mz, slope, intercept, inst):
    """Selected reference CCS (Å²) = slope * corrected drift time (ms) + intercept.

    Figure S1 of the Supporting Information to DOI 10.1021/jacs.4c14267.
    The paper uses He; the same linear model can fit explicit N₂ references.
    Fit coefficients come from the user's calibrants, not the paper's example.
    No charge/reduced-mass normalization is applied in this direct linear fit.
    """
    return slope * td_to_tc(np.asarray(td, dtype=float), mz, inst) + intercept

"""
Constants
"""
u=constants.atomic_mass    # unit mass to convert mass to kg
e=constants.e              # e
kb=constants.k             # Boltzman constant, k_{b}


"""
IMS data processing and CCS calibration utilities.

This module provides two main classes:

1. IMSData
   Handles mzML and Waters RAW data reading, mass-range selection, IMS/MS data processing,
   drift-time conversion to CCS or mobility-related coordinates, and export
   of the converted IMS spectrum.

2. IMSCalibration
   Handles calibration using reference CCS data:
       - blend theory with fixed alpha scale (blend) or free scale and offset (blend_free)
       - power law model for simple ions (power)
       - linear reference CCS versus EDC-corrected drift time (linear)

   After fitting, a one-dimensional interpolation function is constructed
   to convert experimental drift time directly to CCS for a specified ion
   mass and charge state.
"""

class IMSData:
    """
    Container for raw, processed, and calibrated IMS-MS data from one mzML file or Waters RAW directory.

    Attributes
    ----------
    filename : str
        Path to the input mzML file or Waters RAW directory.
    name : str
        File name extracted from the input path.
    raw_data
        IMS tuple returned by read_mzml(), flat RawIMS arrays, or RawMS for MS-only input.
    has_ims : bool
        False for MS-only input; drift-time conversion is then unavailable.
    processed_data : dict or None
        Dictionary containing processed IMS and MS data (DataFrame).
        The keys are 'ims' and 'ms'; 'ims' is empty for MS-only input.
    converted_ims : ndarray or None
        Two-column array containing converted IMS coordinate and normalized
        intensity.
    ccs_converter : callable or None
        Function converting drift time to CCS using the assigned CCS converter
    mz_range
        Mass range used for IMS-MS data extraction.
        [low, high, step]
    """
        
    def __init__(self, filename, raw_function=1):
        self.filename = str(filename)
        self.raw_function = raw_function
        self.name=Path(self.filename).name

        self.raw_data = None
        self._mass_bounds = None
        self.processed_data = None
        self.converted_ims = None

        self.ccs_converter = None

        self.mz_range=None
        
    def read(self, progress_callback=None):
        suffix = Path(self.filename).suffix.lower()
        if suffix == '.raw':
            folder = Path(self.filename)
            if not folder.is_dir():
                raise ValueError('A Waters .raw acquisition must be a directory.')
            names = {p.name.lower() for p in folder.iterdir() if p.is_file()}
            stem = f'_func{self.raw_function:03}'
            # Partial/corrupt IMS sidecars must not silently become MS-only input.
            reader = read_raw_ims if {stem + '.ind', stem + '.cdt'} & names else read_raw_ms
            data = reader(self.filename, function=self.raw_function,
                          progress_callback=progress_callback)
        elif suffix == '.mzml':
            data = read_mzml(self.filename, progress_callback=progress_callback)
        else:
            raise ValueError('Select an .mzML file or a Waters .raw directory.')
        self.raw_data = data
        self._mass_bounds = None
        self.processed_data = None
        self.converted_ims = None
        self.mz_range = None

    @property
    def has_ims(self):
        """Whether the loaded input contains drift-time spectra."""
        return self.raw_data is not None and not isinstance(self.raw_data, RawMS)

    def file_mass_range(self, step=0.01, decimals=4):
        """Return min/max across all loaded mass arrays, including zero-signal points."""
        if self.raw_data is None:
            raise RuntimeError('Read the IMS data before selecting a mass range.')
        if not np.isfinite(step) or step <= 0:
            raise ValueError('Use a positive finite mass step.')
        if self._mass_bounds is None:
            self._mass_bounds = self._scan_mass_bounds()
        minimum, maximum = self._mass_bounds
        precision = 10**decimals
        low = np.floor(minimum * precision) / precision
        high = np.ceil(maximum * precision) / precision
        if low == high:
            padding = max(step, 1 / precision)
            low = max(0, np.floor((low - padding) * precision) / precision)
            high = np.ceil((high + padding) * precision) / precision
        return float(low), float(high), step

    def _scan_mass_bounds(self):
        if isinstance(self.raw_data, (RawIMS, RawMS)):
            masses = self.raw_data.profile_mz if self.has_ims else self.raw_data.mz
            if not masses.size:
                raise ValueError('No mass data were found in the RAW acquisition.')
            if not np.isfinite(masses).all() or np.any(masses < 0):
                raise ValueError('Mass values must be nonnegative and finite.')
            minimum, maximum = masses.min(), masses.max()
        else:
            _, masses, intensities = self.raw_data
            if len(masses) != len(intensities):
                raise ValueError('Mass and intensity arrays must have matching lengths.')
            minimum, maximum = np.inf, -np.inf
            for mz, intensity in zip(masses, intensities):
                mz, intensity = np.asarray(mz), np.asarray(intensity)
                if mz.ndim != 1 or mz.shape != intensity.shape:
                    raise ValueError('Each spectrum needs matching one-dimensional mass and intensity arrays.')
                if not np.all(np.isfinite(mz)) or not np.all(np.isfinite(intensity)) or np.any(mz < 0):
                    raise ValueError('Mass values must be nonnegative and mass/intensity arrays must be finite.')
                if not mz.size:
                    continue
                minimum = min(minimum, mz.min())
                maximum = max(maximum, mz.max())
        if not np.isfinite(minimum):
            raise ValueError('No mass data were found in the input file.')
        return minimum, maximum

    def mass_window_for_dt(self, dt_range, step):
        """Find the strongest DT-selected peak across the file, independent of zoom."""
        low, high, _ = self.file_mass_range(step)
        _, ms = self._extract((low, high, step), dt_range)
        intensity = ms['intensity'].to_numpy()
        if not intensity.size or intensity.max() <= 0:
            raise ValueError('No mass signal in the selected drift-time interval.')
        peak = float(ms['mz'].iat[intensity.argmax()])
        radius = (high - low) / 10
        return max(low, peak - radius), min(high, peak + radius), peak

    def process(self, mass_range, dt_range=None):
        """
        Extract IMS and MS data within a selected mass range.

        Parameters
        ----------
        mass_range
            Mass-to-charge range used for extracting the IMS and MS signals.
        dt_range
            Optional inclusive drift-time limits in ms for the mass spectrum.
            The drift trace retains all times for the requested mass window.

        Notes
        -----
        The processed IMS and MS data are stored in self.processed_data
        as a dictionary with keys 'ims' and 'ms'.
        """
        imsdf, msdf = self._extract(mass_range, dt_range)
        self.converted_ims = None
        self.mz_range = mass_range
        self.processed_data = {'ims': imsdf, 'ms': msdf}

    def _extract(self, mass_range, dt_range):
        if self.raw_data is None:
            raise RuntimeError('Read the IMS data before processing.')
        origin = None
        if dt_range is not None:
            if not self.has_ims:
                raise ValueError('This file contains no drift times.')
            if not np.isfinite(dt_range).all() or dt_range[0] > dt_range[1]:
                raise ValueError('Invalid drift-time interval.')
            origin = self.file_mass_range(mass_range[2])[0]
        if isinstance(self.raw_data, RawMS):
            ms = process_raw_ms(self.raw_data, mass_range)
            imsdf = pd.DataFrame(columns=['dt', 'intensity'], dtype=float)
            msdf = pd.DataFrame(ms, columns=['mz', 'intensity'])
        elif isinstance(self.raw_data, RawIMS):
            ims, ms = process_raw_ims(self.raw_data, mass_range, dt_range, grid_origin=origin)
            imsdf = pd.DataFrame(ims, columns=['dt', 'intensity'])
            msdf = pd.DataFrame(ms, columns=['mz', 'intensity'])
        else:
            imsdf, msdf = process_mzml_imsms(*self.raw_data, mz_range=mass_range,
                                             dt_range=dt_range, grid_origin=origin)
        return imsdf, msdf

    def convert_ims(self):
        """
        Convert the processed drift-time axis using the assigned CCS converter.

        The drift times are passed to self.ccs_converter, while the corresponding
        IMS intensities are normalized using normal_minmax().

        The resulting two-column array is stored in self.converted_ims:
            column 0 : converted IMS coordinate, typically CCS
            column 1 : normalized intensity
        """
        if not self.has_ims:
            raise RuntimeError('No ion-mobility data are available; DT-to-CCS conversion is unavailable.')
        if self.ccs_converter is None:
            raise RuntimeError("No CCS calibration function assigned.")
        if self.processed_data is None:
            raise RuntimeError("Data has not been processed.") 
        ims = self.processed_data['ims']
        dt = ims['dt'].to_numpy()
        intensity = ims['intensity'].to_numpy()
        x = self.ccs_converter(dt)
        y=normal_minmax(intensity)
        valid = np.isfinite(x) & (x > 0)
        if not np.any(valid):
            raise ValueError('No drift times fall within the valid CCS calibration domain.')
        self.excluded_points = int(np.count_nonzero(~valid))
        order = np.argsort(x[valid])
        self.converted_ims=np.column_stack((x[valid], y[valid]))[order]

    def save_ims(self):
        """
        Save the converted IMS spectrum as a two-column text file.
        The output file is written to the same parent directory as the original mzML file or RAW
        directory with the suffix '_ccs_d.dat'.
        """
        if self.converted_ims is None: 
            raise RuntimeError('IMS data has not been converted')
        path = Path(self.filename)
        newname=path.with_name(path.stem+'_ccs_d.dat')
        np.savetxt(newname,self.converted_ims)

class IMSCalibration:
    """
    Fit IMS calibration models and generate drift-time-to-CCS converters.

    Parameters
    ----------
    cal_df : pandas.DataFrame
        Calibration data containing drift time('dt'), reference CCS('ccs N2'), m/z('m/z'), and charge state ('z').
    instrument_params
        Instrument parameters required by the calibration models.

    Attributes
    ----------
    cal_data : pandas.DataFrame
        Experimental calibration dataset.
    inst
        Instrument parameters.
    method : str or None
        Current calibration method.
    fit_results : dict
        Optimization results for fitted calibration models.
    fit_functions : dict
        Interpolation functions generated from fitted calibration models.
    """

    def __init__(self, cal_df, instrument_params, linear_gas='He'):

        self.cal_data = validate_calibration(cal_df)
        self.inst = instrument_params
        if linear_gas not in ('N2', 'He'):
            raise ValueError("linear_gas must be 'N2' or 'He'")
        self.linear_gas = linear_gas
        self.method = None
        self.fit_results = {}
        self.fit_functions={}

    @property
    def ccs_gas(self):
        """Gas associated with the fitted reference CCS values."""
        return self.linear_gas if self.method == 'linear' else 'N2'

    def linear_reference_ccs(self):
        """Return the selected gas's explicit reference CCS values in Å²."""
        column = 'ccs he' if self.linear_gas == 'He' else 'ccs N2'
        if column not in self.cal_data:
            raise ValueError(f'Linear calibration requires a {column} column in nm².')
        values = pd.to_numeric(self.cal_data[column], errors='raise').to_numpy(dtype=float)
        if not np.all(np.isfinite(values)) or np.any(values <= 0):
            raise ValueError(f'Linear calibration needs positive finite {column} values in every row (nm²).')
        return values * 100

    def fit(self, method):
        """Fit the selected model and report in-sample R² and RMSE.

        The fitted response is measured drift time (ms) for both Blend modes
        and reference CCS (Å²) for Power law and Linear. The free Blend
        parameter order is (a, g, t0, d), the original order is (g, t0, d).
        """
        if method not in ('blend', 'blend_free', 'power', 'linear'):
            raise ValueError("method must be 'blend', 'blend_free', 'power' or 'linear'")
        validate_instrument(self.inst)
        
        td = self.cal_data['dt'].to_numpy()
        omega = self.cal_data['ccs N2'].to_numpy()*100
        mz = self.cal_data['m/z'].to_numpy()
        z = self.cal_data['z'].to_numpy()

        if method in ('blend', 'blend_free'):
            free = method == 'blend_free'
            names = ('a', 'g', 't₀', 'd') if free else ('g', 't₀', 'd')
            if len(td) < len(names) or np.unique(z).size < 2:
                raise ValueError(f'Blend fitting requires at least {len(names)} calibrants '
                                 'covering at least two charge states.')
            mobility = ccs_to_mob(omega * 1e-20, z, cal_mu_kg(mz*z, self.inst.m_n2), self.inst)
            # Keep the alpha expansion in its real-valued gamma domain.
            upper_g = min(0.99, 0.999 / np.max(mob_to_gamma(mobility, self.inst)))
            if upper_g <= 0.05:
                raise ValueError('Instrument settings/calibrants are outside the blend model domain.')
            args = (td, omega, mz, z, self.inst)
            initial_g = min(0.5, (0.05 + upper_g) / 2)
            if free:
                fit = least_squares(_residual_blend_free,
                                    x0=[1.0, initial_g, 0.25, 0.0], args=args,
                                    bounds=([0.0, 0.05, -np.inf, -20.0],
                                            [np.inf, upper_g, np.inf, 20.0]),
                                    x_scale='jac', max_nfev=2000)
                # Preserve optimizer diagnostics in their original coordinates.
                params = np.r_[np.sqrt(fit.x[0]), fit.x[1:]]
                result = OptimizeResult(x=params, fun=fit.fun, cost=fit.cost, success=fit.success,
                                        message=fit.message, optimizer_result=fit)
            else:
                fit = least_squares(residual_blend,
                                    x0=[initial_g, 0.25, 0.0], args=args,
                                    bounds=([0.05, 0.0, -20.0], [upper_g, 0.8, 20.0]))
                result = fit
            if np.linalg.matrix_rank(fit.jac) < len(names):
                raise ValueError('Calibrants do not independently constrain ' + ', '.join(names) + '.')
            result.blend_params = result.x if free else np.r_[1.0, result.x]
            result.bound_parameters = [name for name, active in zip(names, fit.active_mask) if active]
            observed = td
        elif method == 'power':
            if np.any(td_to_tc(td, mz, self.inst) <= 0):
                raise ValueError('Power-law fitting requires positive EDC-corrected drift times.')
            observed = omega
            result = least_squares(residual_power,
                                   x0=[0.1, 1.0],
                                   args=(td, omega, mz, z,self.inst))
        else:  # Direct linear fit of selected reference CCS to corrected time.
            corrected = td_to_tc(td, mz, self.inst)
            if np.any(corrected <= 0):
                raise ValueError('Linear fitting requires positive EDC-corrected drift times.')
            reference_ccs = self.linear_reference_ccs()
            design = np.column_stack((corrected, np.ones_like(corrected)))
            coefficients, _, rank, _ = np.linalg.lstsq(design, reference_ccs, rcond=None)
            if rank < 2:
                raise ValueError('Linear fitting needs at least two distinct corrected drift times.')
            residual = design @ coefficients - reference_ccs
            observed = reference_ccs
            result = OptimizeResult(x=coefficients, success=True, fun=residual,
                                    message='Linear least-squares fit completed.')

        if not result.success or not np.all(np.isfinite(result.x)) or not np.all(np.isfinite(result.fun)):
            raise ValueError('Calibration did not converge: ' + result.message)
        # Adding back the same EDC term to both times leaves Blend residuals unchanged.
        result.observed = observed
        result.predicted = observed + result.fun
        total = np.sum((observed - observed.mean())**2)
        result.r_squared = 1 - np.sum(result.fun**2) / total if np.ptp(observed) > 0 else np.nan
        result.rmse = np.sqrt(np.mean(result.fun**2))
        result.rmse_unit = 'ms' if method in ('blend', 'blend_free') else 'Å²'
        self.method = method
        self.fit_results[self.method] = result
        return result

    def converter(self, mass_info):
        """
        Generate a drift-time-to-CCS converter for specified ions.

        Parameters
        ----------
        mass_info : tuple
            Ion information given as (m/z, z) or as (np.array, np.array)

        Returns
        -------
        callable
            One-dimensional interpolation function converting drift time
            to CCS.
        """ 
            
        if len(mass_info) != 2 or not np.all(np.isfinite(mass_info)) or np.any(np.asarray(mass_info) <= 0):
            raise ValueError('Target m/z and charge must be positive finite numbers.')
        if self.method is None:
            raise RuntimeError("Calibration method has not been selected.")
        
        if self.method == 'power':
            return self._power_converter(mass_info)
        elif self.method in ('blend', 'blend_free'):
            return self._blend_converter(mass_info)
        elif self.method == 'linear':
            return self._linear_converter(mass_info)

    def _linear_converter(self, mass_info):
        mz, _ = mass_info
        slope, intercept = self.fit_results['linear'].x

        def td_to_ccs(td):
            td = np.asarray(td, dtype=float)
            values = linear_model(td, mz, slope, intercept, self.inst)
            return np.where(td_to_tc(td, mz, self.inst) > 0, values, np.nan)

        self.fit_functions['linear'] = td_to_ccs
        return td_to_ccs

    def _blend_converter(self,mass_info):
        """
        Construct a 1-d CCS interpolation function using the blend calibration model.

        Notes
        -----
        A dense CCS grid is first converted through the fitted physical model
        to drift time. 
        The resulting numerical relationship is then inverted
        using one-dimensional interpolation.
        """
        
        mz,z=mass_info
        a, g, t0, d = self.fit_results[self.method].blend_params

        omega_grid = np.linspace(100,5000,10000)   # define ccs (\\A)^2 range
        v_grid = ccs_to_v(omega_grid,*mass_info,a,g,self.inst,d=d)
        td_grid=tc_to_td(v_to_tc(v_grid,t0,self.inst),mz,self.inst)
        valid = np.isfinite(td_grid) & (v_grid > 0)
        if np.count_nonzero(valid) < 2:
            raise ValueError('No valid blend calibration domain for this ion.')
        # The truncated blend expansion may turn around at low CCS. Never
        # sort that multivalued curve by time: select a contiguous increasing
        # branch supported by the calibrants instead. Map their CCS to the
        # target ion at equal reduced CCS (Omega * sqrt(mu) / z), using the
        # same mass/charge normalization as the power-law model.
        reference = self.cal_data
        target_mu = cal_mu_da(mz*z, self.inst.m_n2)
        reference_mu = cal_mu_da(reference['m/z'].to_numpy()*reference['z'].to_numpy(),
                                 self.inst.m_n2)
        support = (reference['ccs N2'].to_numpy()*100 * z / reference['z'].to_numpy()
                   * np.sqrt(reference_mu / target_mu))
        indices = np.flatnonzero(valid)
        breaks = np.flatnonzero((np.diff(indices) != 1) |
                               (np.diff(td_grid[indices]) <= 0)) + 1
        branches = np.split(indices, breaks)
        supported = [branch for branch in branches if len(branch) >= 2
                     and omega_grid[branch[0]] <= support.min()
                     and omega_grid[branch[-1]] >= support.max()]
        if len(supported) != 1:
            raise ValueError('No unique increasing blend branch covers the calibration '
                             'reference range for this ion. Check instrument settings and calibrants.')
        branch = supported[0]

        td_to_omega = interp1d(td_grid[branch],omega_grid[branch],
                               bounds_error=False,
                               fill_value=np.nan
                               )   # interpret calibration curve: ccs=f(velocity)
        self.fit_functions[self.method] = td_to_omega
        return td_to_omega

    def _power_converter(self,mass_info):
        """
        Construct a 1-d CCS interpolation function using the power-law calibration model.
        """
        mz, z = mass_info
        a, b = self.fit_results['power'].x
        def td_to_omega(td):
            td = np.asarray(td, dtype=float)
            with np.errstate(invalid='ignore', divide='ignore'):
                omega = power_law_model((td, mz, z), a, b, self.inst)
            return np.where(td_to_tc(td, mz, self.inst) > 0, omega, np.nan)
        self.fit_functions['power']=td_to_omega
        return td_to_omega


CALIBRATION_COLUMNS = ('dt', 'm/z', 'z', 'ccs N2')
INSTRUMENT_DEFAULTS = dict(w_height=35.0, w_v=900.0, P_ims=194.0,
                           T_ims=300.0, lam=0.012, L_ims=0.254,
                           m_n2=28.0134, C_EDC=1.5800,
                           voltage_factor=SYNAPT_G2_VOLTAGE_FACTOR)


def default_instrument():
    """Illustrative defaults; replace with the acquisition's .extern values."""
    return SimpleNamespace(**INSTRUMENT_DEFAULTS)


def validate_instrument(inst):
    for name in INSTRUMENT_DEFAULTS:
        if name == 'voltage_factor':
            _validate_voltage_factor(getattr(inst, name, SYNAPT_G2_VOLTAGE_FACTOR))
            continue
        value = getattr(inst, name)
        if not np.isfinite(value) or value < 0 or (name != 'C_EDC' and value == 0):
            raise ValueError(f'Invalid instrument parameter: {name}')


def validate_calibration(frame):
    """Validate calibration columns while preserving optional metadata columns."""
    frame = frame.copy()
    frame.columns = frame.columns.astype(str).str.strip()
    if frame.columns.duplicated().any():
        raise ValueError('Calibration column names must be unique.')
    missing = set(CALIBRATION_COLUMNS) - set(frame.columns)
    if missing:
        raise ValueError('Missing calibration columns: ' + ', '.join(sorted(missing)))
    for column in CALIBRATION_COLUMNS:
        frame[column] = pd.to_numeric(frame[column], errors='raise')
    values = frame[list(CALIBRATION_COLUMNS)].to_numpy(dtype=float)
    if len(frame) < 2 or not np.all(np.isfinite(values)) or np.any(values <= 0):
        raise ValueError('Calibration needs at least two rows of positive finite values.')
    if frame['dt'].nunique() < 2:
        raise ValueError('Calibration needs at least two distinct drift times.')
    if not np.all(frame['z'] == np.floor(frame['z'])):
        raise ValueError('Calibration charge states must be positive integers.')
    return frame


def read_calibration(filename):
    """Read CSV or tab-separated tables with the required calibration headers.

    Use tabs or commas: the header 'ccs N2' contains a space.
    An exported dataframe index is ignored; other metadata are preserved.
    Completely empty spreadsheet-export rows are ignored. Partially filled
    calibration rows still undergo the normal required-field validation.
    """
    frame = pd.read_csv(filename, sep=None, engine='python')
    frame = frame.loc[:, ~frame.columns.astype(str).str.startswith('Unnamed:')]
    frame = frame.replace(r'^\s*$', np.nan, regex=True).dropna(how='all').reset_index(drop=True)
    return validate_calibration(frame)


def get_ciu(name):
    match = re.search(r'CIU[-_ ]?(\d+)', name, flags=re.IGNORECASE)
    return int(match.group(1)) if match else pd.NA


def get_ims(name, mass_range=(1765.0, 1767.0, 0.01)):
    """Batch extraction helper with an overridable mass window."""
    data = IMSData(name)
    data.read()
    data.process(mass_range)
    return data.processed_data['ims']


def ccs_n2_he(value):
    """Built-in empirical N2-to-He conversion (input/output in Å²).

    No verified primary citation has been established for these coefficients.
    This is not a universal gas conversion or a formula attributed to the
    calibration-method papers. Assess its suitability for the intended
    calibrants and experimental conditions before using the converted values.
    """
    return (np.asarray(value) - 295.497698646868) / 1.03912101678137
