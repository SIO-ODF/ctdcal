import datetime

import pytest

from ctdcal.processors.sbe_reader import SBEReader


@pytest.fixture
def reader():
    # Skip __init__, which needs a full .hex/.xmlcon pair; the time helpers
    # only use the instance for other helper methods and raw_comments.
    return object.__new__(SBEReader)


class TestSBETime:
    def test_scan_time(self, reader):
        # scan time counts seconds from 1970-01-01, i.e. the Unix epoch
        assert reader._sbe_time("00000000", "scan") == 0.0
        assert reader._sbe_time("0x0000003C", "scan") == 60.0

    def test_nmea_time(self, reader):
        # NMEA time counts seconds from 2000-01-01 UTC
        epoch_2000 = datetime.datetime(
            2000, 1, 1, tzinfo=datetime.timezone.utc
        ).timestamp()
        assert reader._sbe_time("00000000", "nmea") == epoch_2000
        assert reader._sbe_time("0000003C", "nmea") == epoch_2000 + 60

    def test_bad_input(self, reader):
        with pytest.raises(Exception, match="too long"):
            reader._sbe_time("000000000", "scan")
        with pytest.raises(Exception, match="too short"):
            reader._sbe_time("0000", "scan")
        with pytest.raises(Exception, match="nmea"):
            reader._sbe_time("00000000", "spam")


class TestSBETimeCreate:
    def test_scan_and_nmea(self, reader):
        t = datetime.datetime(2000, 1, 1, 0, 1, 0)
        seconds_since_1970 = 946684860  # 2000-01-01 00:01:00 UTC
        assert reader._sbe_time_create(t, "scan") == reader._reverse_bytes(
            bytearray(hex(seconds_since_1970), "utf-8")
        )
        assert reader._sbe_time_create(t, "nmea") == reader._reverse_bytes(
            bytearray(hex(60), "utf-8")
        )

    def test_naive_and_utc_aware_match(self, reader):
        naive = datetime.datetime(2024, 6, 1, 12, 0, 0)
        aware = naive.replace(tzinfo=datetime.timezone.utc)
        assert reader._sbe_time_create(naive) == reader._sbe_time_create(aware)


def test_sbe_time_seq(reader):
    # second to last header comment ends with the start time, as in a .hex file
    reader.raw_comments = [
        ["*", "System", "UTC", "=", "Jun", "01", "2024", "12:00:00"],
        ["*", "last", "comment"],
    ]
    start = datetime.datetime(2024, 6, 1, 12, tzinfo=datetime.timezone.utc)
    out = reader._sbe_time_seq(["a"] * 25)  # 24 Hz: 25th scan is 1 s later

    assert len(out) == 25
    assert out[0] == "a" + str(start.timestamp())
    assert out[23] == "a" + str(start.timestamp())
    assert out[24] == "a" + str(start.timestamp() + 1)
