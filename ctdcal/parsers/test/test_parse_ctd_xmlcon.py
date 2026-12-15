from pathlib import Path

import pytest

from ctdcal.parsers.parse_ctd_xmlcon import get_sbe43_coef, parse_coeffs

# Minimal SBE43 sensor block, shaped like a Sea-Bird .XMLCON file
XMLCON = """<?xml version="1.0" encoding="UTF-8"?>
<SBE_InstrumentConfiguration>
  <Instrument>
    <SensorArray>
      <Sensor index="5" SensorID="38">
        <OxygenSensor SensorID="38">
          <CalibrationCoefficients equation="0">
            <Boc>0.0</Boc>
            <Tcor>0.0019</Tcor>
          </CalibrationCoefficients>
          <CalibrationCoefficients equation="1">
            <Soc>0.4567</Soc>
            <offset>-0.5050</offset>
            <Tau20>1.1</Tau20>
            <E>0.036</E>
          </CalibrationCoefficients>
        </OxygenSensor>
      </Sensor>
    </SensorArray>
  </Instrument>
</SBE_InstrumentConfiguration>
"""


@pytest.fixture
def rawdir(tmp_path):
    raw = tmp_path / "raw"
    raw.mkdir()
    for cast in ["00101", "00201"]:
        Path(raw, f"{cast}.XMLCON").write_text(XMLCON)
    return raw


def test_get_sbe43_coef(rawdir, tmp_path):
    outdir = tmp_path / "out"
    outdir.mkdir()
    get_sbe43_coef(["00101"], rawdir, outdir)

    # Soc, offset, Tau20, Tcor, E, one per line
    lines = Path(outdir, "00101_sbe43_coeffs.csv").read_text().split()
    assert [float(x) for x in lines] == [0.4567, -0.5050, 1.1, 0.0019, 0.036]


def test_parse_coeffs_creates_caldir(rawdir, tmp_path):
    caldir = tmp_path / "cal"
    parse_coeffs(["00101", "00201"], rawdir, caldir)
    assert sorted(p.name for p in caldir.iterdir()) == [
        "00101_sbe43_coeffs.csv",
        "00201_sbe43_coeffs.csv",
    ]


def test_get_sbe43_coef_missing_file(rawdir, tmp_path):
    with pytest.raises(FileNotFoundError):
        get_sbe43_coef(["99999"], rawdir, tmp_path)
