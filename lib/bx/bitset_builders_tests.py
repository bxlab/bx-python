import pytest

from bx.bitset_builders import (
    binned_bitsets_from_bed_file,
    binned_bitsets_from_file,
)


@pytest.mark.parametrize("build", [binned_bitsets_from_file, binned_bitsets_from_bed_file])
@pytest.mark.parametrize(("first", "other"), [("long", "short"), ("short", "long")])
def test_downstream_padding_on_revisited_chromosome(build, first, other):
    lens = {"long": 12, "short": 8}
    lines = [f"{first} 0 1", f"{other} 0 1", f"{first} 6 7"]

    bitsets = build(lines, downstream_pad=5, lens=lens)

    assert bitsets[first].count_range(6, lens[first] - 6) == lens[first] - 6
    assert bitsets[other].count_range(6, lens[other] - 6) == 0
