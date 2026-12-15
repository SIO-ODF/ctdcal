import numpy as np
import pandas as pd

from ctdcal.formats.exchange import _fill_surface_data


def test_fill_surface_data():
    df = pd.DataFrame(
        {
            "CTDPRS": [5.0, 6.0, 7.0],
            "CTDTMP": [10.0, 9.0, 8.0],
            "CTDTMP_FLAG_W": [2, 2, 2],
        }
    )
    out = _fill_surface_data(df, bin_size=2)

    # surface bins at 1 and 3 dbar are added above the first scan at 5 dbar
    np.testing.assert_array_equal(out["CTDPRS"], [1.0, 3.0, 5.0, 6.0, 7.0])
    # filled rows copy the first real scan and are flagged 6 (interpolated)
    np.testing.assert_array_equal(out["CTDTMP"], [10.0, 10.0, 10.0, 9.0, 8.0])
    np.testing.assert_array_equal(out["CTDTMP_FLAG_W"], [6, 6, 2, 2, 2])
    assert "interp_bool" not in out.columns
    # input is not modified
    assert len(df) == 3
