"""A list of samples and their populations, from a spreadsheet.

The project keeps the list, so that files added later get their population too.
"""

import csv
import re
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field

from fla_pipeline.models.sample import SAMPLE, Sample
from fla_pipeline.pools import name_without_pool
from fla_pipeline.repeats import REPEAT_ENDING, suggest_roles

SAMPLE_COLUMNS = {"sample", "sample name", "name", "id", "sample id", "individual"}
POPULATION_COLUMNS = {"population", "pop", "group", "site", "location"}


def read_sample_list(text: str) -> dict[str, str]:
    """Population by sample name, from rows separated by tabs, commas or semicolons."""
    text = text.lstrip("\ufeff").strip()
    if not text:
        return {}
    first_line = text.splitlines()[0]
    separator = next((s for s in "\t;," if s in first_line), None)
    if separator is None:
        raise ValueError("The list needs two columns: Sample and Population.")
    rows = [
        [cell.strip() for cell in row]
        for row in csv.reader(text.splitlines(), delimiter=separator)
        if any(cell.strip() for cell in row)
    ]
    header = [cell.casefold().replace("_", " ") for cell in rows[0]]
    name_at = next((i for i, h in enumerate(header) if h in SAMPLE_COLUMNS), None)
    place_at = next((i for i, h in enumerate(header) if h in POPULATION_COLUMNS), None)
    if name_at is None and place_at is None and len(header) == 2:
        name_at, place_at = 0, 1  # two columns without a header
    elif name_at is None or place_at is None:
        raise ValueError("Name the columns Sample and Population.")
    else:
        rows = rows[1:]

    found: dict[str, str] = {}
    spelled: dict[str, str] = {}
    for row in rows:
        row = [*row, *[""] * len(header)]
        # Spreadsheets can write a sample called 4 as 4.0.
        name, population = re.sub(r"^(\d+)\.0+$", r"\1", row[name_at]), row[place_at]
        if not name or not population:
            continue
        before = spelled.setdefault(name.casefold(), name)
        if found.setdefault(before, population) != population:
            raise ValueError(
                f"{name} is in the list twice, in {found[before]} and {population}."
            )
    if not found:
        raise ValueError("No row has both a sample and a population.")
    return found


@dataclass
class Match:
    populations: dict[str, str] = field(default_factory=dict)  # by sample_id
    not_listed: list[str] = field(default_factory=list)  # names of loaded samples
    not_loaded: list[str] = field(default_factory=list)  # names in the list


def match_list(
    listed: Mapping[str, str], samples: Mapping[str, Sample], pools: Iterable[str] = ()
) -> Match:
    """Find every file of each listed sample: all its pools and repeats."""
    by_name = {name.casefold(): population for name, population in listed.items()}
    suggested = suggest_roles(samples, list(pools))
    match = Match()
    seen = set()
    for sample_id, sample in samples.items():
        name = name_without_pool(sample)
        # The name itself comes first, in case it only looks like a repeat.
        keys = [name.casefold(), REPEAT_ENDING.sub("", name).casefold()]
        key = next((k for k in keys if k in by_name), None)
        if key is not None:
            seen.add(key)
            match.populations[sample_id] = by_name[key]
        else:
            role = suggested.get(sample_id)
            kinds = {sample.kind, role.kind if role else SAMPLE}
            if kinds == {SAMPLE} and name not in match.not_listed:
                match.not_listed.append(name)
    match.not_loaded = [name for name in listed if name.casefold() not in seen]
    return match
