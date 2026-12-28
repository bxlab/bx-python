import random
from tempfile import mktemp

from bx import interval_index_file
from bx.interval_index_file import Indexes


def test_offsets():
    assert interval_index_file.offsets_for_max_size(512 * 1024 * 1024 - 1) == [
        512 + 64 + 8 + 1,
        64 + 8 + 1,
        8 + 1,
        1,
        0,
    ]


def test_interval_index_file():
    ix = Indexes()
    chrs = []
    for i in range(5):
        intervals = []
        name = f"seq{i}"
        max = random.randint(0, interval_index_file.MAX)
        # print name, "size", max
        for i in range(500):
            start = random.randint(0, max)
            end = random.randint(0, max)
            if end < start:
                end, start = start, end
            ix.add(name, start, end, i, max=interval_index_file.MAX)
            intervals.append((start, end, i))
        chrs.append(intervals)
    fname = mktemp()
    f = open(fname, "wb")
    ix.write(f)
    f.close()
    del ix

    ix = Indexes(fname)
    for i in range(5):
        intervals = chrs[i]
        name = f"seq{i}"
        for i in range(100):
            start = random.randint(0, max)
            end = random.randint(0, max)
            if end < start:
                end, start = start, end
            query_intervals = set()
            for s, e, i in intervals:
                if e > start and s < end:
                    query_intervals.add((s, e, i))
            result = ix.find(name, start, end)
            for inter in result:
                assert inter in query_intervals


def test_zero():
    ix = Indexes()
    ix.add("t.idx", 0, 0, 1, 123)


def _check_write_and_read(path, expected_version):
    # Sorted intervals of different sizes, to fill bins at different levels
    intervals = {
        "chr1": [(10, 20, 1), (100, 5_000_000, 2**35), (300_000, 300_100, 2)],
        "chr2": [(5, 15, 3)],
    }
    ix = Indexes()
    for name, name_intervals in intervals.items():
        for start, end, val in name_intervals:
            ix.add(name, start, end, val)
    with path.open("wb") as f:
        ix.write(f)

    ix = Indexes(path)
    assert ix.version == expected_version
    assert set(ix.indexes) == set(intervals)
    for name, name_intervals in intervals.items():
        assert ix.find(name, 0, interval_index_file.DEFAULT_MAX) == name_intervals
    assert ix.find("chr1", 15, 200) == [(10, 20, 1), (100, 5_000_000, 2**35)]


def test_write_and_read_version_2(tmp_path):
    _check_write_and_read(tmp_path / "test.index", expected_version=2)


def test_write_and_read_version_3(tmp_path, monkeypatch):
    # Pretend that any file is too large for 32-bit offsets
    monkeypatch.setattr(interval_index_file, "_MAX_32_BIT_OFFSET_FILE_SIZE", 0)
    _check_write_and_read(tmp_path / "test.index", expected_version=3)
