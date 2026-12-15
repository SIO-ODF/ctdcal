from unittest.mock import patch

from ctdcal.processors import proc_oxy_ctd

# Minimal SBE43 sensor block, shaped like a Sea-Bird .XMLCON file
XMLCON = """<?xml version="1.0" encoding="UTF-8"?>
<SBE_InstrumentConfiguration>
  <OxygenSensor SensorID="38">
    <CalibrationCoefficients equation="0">
      <Tcor>0.0019</Tcor>
    </CalibrationCoefficients>
    <CalibrationCoefficients equation="1">
      <Soc>0.4567</Soc>
      <offset>-0.5050</offset>
      <Tau20>1.1</Tau20>
      <E>0.036</E>
    </CalibrationCoefficients>
  </OxygenSensor>
</SBE_InstrumentConfiguration>
"""


def test_get_sbe_coef(tmp_path):
    (tmp_path / "00101.XMLCON").write_text(XMLCON)
    with (
        patch.object(proc_oxy_ctd, "get_ssscc_list", return_value=["00101"]),
        patch.dict(proc_oxy_ctd.cfg.dirs, {"raw": f"{tmp_path}/"}),
    ):
        coefs = proc_oxy_ctd._get_sbe_coef()
    assert coefs == (0.4567, -0.5050, 1.1, 0.0019, 0.036)
