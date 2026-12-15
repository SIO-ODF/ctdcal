import numpy as np

from ctdcal.processors.convert_legacy import ctd_align


def test_ctd_align():
    data = np.zeros(48, dtype=[("t", float), ("c", float)])
    data["c"] = np.arange(48, dtype=float)

    # advance "c" by 0.5 s (12 scans at 24 Hz), padding the end with the last value
    out = ctd_align(data.copy(), "c", 0.5)
    np.testing.assert_array_equal(out["c"][:36], np.arange(12, 48))
    np.testing.assert_array_equal(out["c"][36:], np.full(12, 47.0))
    np.testing.assert_array_equal(out["t"], data["t"])  # other columns untouched
    assert out["c"].dtype == float

    # no advance requested: data returned unchanged
    np.testing.assert_array_equal(ctd_align(data.copy(), "c", 0.0), data)
    assert ctd_align() is None
