"""All markers as one table, as in a spreadsheet, and checks between them."""

from collections.abc import Collection, Iterable, Mapping, Sequence
from itertools import combinations
from typing import Any, NamedTuple

from fla_pipeline.config import MarkerConfig

COLUMNS = ("Marker", "Pool", "Dye", "From", "To", "Repeat")


class Row(NamedTuple):
    before: MarkerConfig | None  # None for a new marker
    after: MarkerConfig


def to_row(marker: MarkerConfig) -> dict[str, Any]:
    values = (marker.marker, marker.pool, marker.channel, *marker.bins)
    return dict(zip(COLUMNS, (*values, marker.repeat_unit or 1)))


def edited_markers(
    markers: Sequence[MarkerConfig],
    edited: Mapping[int, Mapping[str, Any]],
    added: Iterable[Mapping[str, Any]],
    deleted: Collection[int],
    dyes: Collection[str],
) -> tuple[list[Row], list[str]]:
    """The markers after editing the table, and what is wrong with it."""
    drafts: list[tuple[MarkerConfig | None, dict[str, Any]]] = [
        (marker, to_row(marker) | dict(edited.get(i, {})))
        for i, marker in enumerate(markers)
        if i not in deleted
    ]
    drafts += [(None, dict(row)) for row in added if any(map(_filled, row.values()))]

    rows, problems = [], []
    names: set[str] = set()
    known = {dye.casefold().removeprefix("6-"): dye for dye in dyes}
    for before, row in drafts:
        name = _text(row.get("Marker"))
        if not name:
            problems.append("Every marker needs a name.")
            continue
        if name in names:
            problems.append(f"{name} is in the table twice.")
            continue
        names.add(name)
        dye = _text(row.get("Dye"))
        dye = known.get(dye.casefold().removeprefix("6-"), dye)
        if dye not in dyes and not (before and before.channel == dye):
            problems.append(f"{name}: the dye must be one of {', '.join(dyes)}.")
            continue
        numbers = [_whole(row.get(column)) for column in ("From", "To", "Repeat")]
        if None in numbers:
            problems.append(f"{name}: From, To and Repeat must be whole numbers.")
            continue
        low, high, repeat = (number or 0 for number in numbers)
        if not 0 <= low <= high or repeat < 1:
            problems.append(f"{name}: From can't be above To, or Repeat below 1.")
            continue
        changes = {
            "marker": name,
            "pool": _text(row.get("Pool")),
            "channel": dye,
            "bins": (low, high),
            "repeat_unit": repeat,
        }
        if before:
            after = before.model_copy(update=changes)
        else:
            after = MarkerConfig.model_validate(changes)
        rows.append(Row(before, after))
    return rows, problems


def _filled(value: Any) -> bool:
    return value is not None and value == value and value != ""  # NaN is not itself


def _text(value: Any) -> str:
    return str(value).strip() if _filled(value) else ""


def _whole(value: Any) -> int | None:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return int(number) if number.is_integer() else None


def overlapping(markers: Iterable[MarkerConfig]) -> list[tuple[str, str]]:
    """Markers in one tube with the same dye and overlapping ranges."""
    return [
        (one.marker, other.marker)
        for one, other in combinations(markers, 2)
        if one.channel == other.channel
        and (one.pool == other.pool or "" in (one.pool, other.pool))
        and one.bins[0] < other.bins[1]
        and other.bins[0] < one.bins[1]
    ]
