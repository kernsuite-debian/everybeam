"""
Benchmark: single call vs multiple frequencies and stations call of ``station_response``

This benchmark measures the wall-clock difference between the two strategies.

Usage
-----
    DATA_DIR=<path> PYTHONPATH=<build>/python pytest array_response.py -v
"""

import os

import numpy as np
import pytest

import everybeam as eb

# Fixed evaluation parameters (from test_pybindings.py lba_setup)
TIME_MJD_S: float = 4.92183348e09
# Source direction and beam-centre in ITRF cartesian (unit vector)
DIRECTION = np.array([0.667806, -0.0770635, 0.740335])
STATION0 = np.array([0.655743, -0.0670973, 0.751996])


# ---------------------------------------------------------------------------
# Shared fixture (module-scoped so setup only runs once per session)
# ---------------------------------------------------------------------------
@pytest.fixture(scope="module")
def ms_path():
    return os.path.join(os.environ["DATA_DIR"], "LOFAR_LBA_MOCK.ms")


@pytest.fixture(
    scope="module", params=[1, 16, 64, 128], ids=lambda n: f"n_channels={n}"
)
def lba_params(ms_path, request):
    """Load telescope and build arrays for the benchmark.

    Parametrised by ``n_channels`` so the frequency-scaling behaviour of both
    implementations can be compared across realistic sub-band counts.
    """
    n_channels = request.param
    telescope = eb.load_telescope(ms_path)
    freq_lo = telescope.channel_frequency(0)
    freq_hi = telescope.channel_frequency(telescope.nr_channels - 1)
    freqs = np.linspace(freq_lo, freq_hi, n_channels)
    station_ids = np.arange(telescope.nr_stations, dtype=np.uint64)
    scale = np.ones(n_channels, dtype=np.float64)
    return telescope, station_ids, freqs, scale


# ---------------------------------------------------------------------------
# The two implementations under comparison
# ---------------------------------------------------------------------------
def loop_array_response(
    telescope: eb.LOFAR,
    time: float,
    station_ids: np.ndarray,
    freqs: np.ndarray,
    direction: np.ndarray,
    station0: np.ndarray,
    scale: np.ndarray,
) -> np.ndarray:
    """Current beams.py strategy: one ``station_response`` call per (stn, freq)."""
    nstations = len(station_ids)
    nfreqs = len(freqs)
    beams = np.empty((nstations, nfreqs, 2, 2), dtype=np.complex128)
    for i, stn in enumerate(station_ids):
        for j, freq in enumerate(freqs):
            beams[i, j] = (
                telescope.station_response(
                    time, int(stn), freq, direction, station0
                )
                * scale[j]
            )
    return beams


def bulk_array_response(
    telescope: eb.LOFAR,
    time: float,
    station_ids: np.ndarray,
    freqs: np.ndarray,
    direction: np.ndarray,
    station0: np.ndarray,
    scale: np.ndarray,
) -> np.ndarray:
    """Vectorised replacement: single call for all stations and frequencies.

    ``telescope.station_response(times, station_ids, freqs, direction,
    station0)`` returns shape ``[n_times, n_stations, n_freqs, 2, 2]``.
    Squeezing the time dimension and broadcasting ``scale`` gives the same
    ``[nstations, nfreqs, 2, 2]`` output as the loop version.
    """
    times = np.array([time])
    # shape: (1, nstations, nfreqs, 2, 2)
    result = telescope.station_response(
        times, station_ids, freqs, direction, station0
    )
    # squeeze time, broadcast scale: (nfreqs,) -> (1, nfreqs, 1, 1)
    return result[0] * scale[np.newaxis, :, np.newaxis, np.newaxis]


# ---------------------------------------------------------------------------
# Pytest: correctness
# ---------------------------------------------------------------------------
def test_results_match(lba_params):
    """Bulk and loop outputs must agree to floating-point precision."""
    telescope, station_ids, freqs, scale = lba_params
    loop = loop_array_response(
        telescope, TIME_MJD_S, station_ids, freqs, DIRECTION, STATION0, scale
    )
    bulk = bulk_array_response(
        telescope, TIME_MJD_S, station_ids, freqs, DIRECTION, STATION0, scale
    )
    np.testing.assert_allclose(
        loop,
        bulk,
        rtol=1e-5,
        err_msg="loop and bulk results diverge",
    )


def test_bench_loop(lba_params, benchmark):
    telescope, station_ids, freqs, scale = lba_params
    benchmark(
        loop_array_response,
        telescope,
        TIME_MJD_S,
        station_ids,
        freqs,
        DIRECTION,
        STATION0,
        scale,
    )


def test_bench_bulk(lba_params, benchmark):
    telescope, station_ids, freqs, scale = lba_params
    benchmark(
        bulk_array_response,
        telescope,
        TIME_MJD_S,
        station_ids,
        freqs,
        DIRECTION,
        STATION0,
        scale,
    )
