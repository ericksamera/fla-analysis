"""What a saved project looks like: a ZIP file to keep, or the parts of an autosave.

Both hold the project without its traces, and beside it one file for each trace.
"""

import base64
import gzip
import io
import json
import re
import zipfile
from collections import Counter
from collections.abc import Mapping
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, BinaryIO

import numpy as np

from fla_pipeline.export.tables import review_table
from fla_pipeline.models.trace import Trace
from fla_pipeline.project import Project

PROJECT = "project.json"
ABOUT = "about.txt"
GENOTYPES = "genotypes.csv"
TRACE = re.compile(r"traces/\d+\.json")
MOST_BYTES = 500_000_000  # unpacked; a plate of 384 is under 100 MB
PART_SIZE = 4_000_000  # of an autosave, so that no message is too large
ABOUT_TEXT = """This is a FLAre project. Open it in FLAre with Open.

project.json    Markers, genotypes, reviews and settings
traces          The signal of each sample
genotypes.csv   Every genotype, to read in a spreadsheet. FLAre does not read it back.
"""


def file_name(name: str) -> str:
    """A name every computer accepts."""
    allowed = re.sub(r'[<>:"/\\|?*\x00-\x1f]+', "_", name).strip(" .")
    return f"{allowed or 'project'}.zip"


def suggest_name(project: Project) -> str:
    """The plate most samples are from, which the instrument wrote in the files."""
    plates = Counter(
        sample.trace.plate
        for sample in project.samples.values()
        if sample.trace and sample.trace.plate
    )
    return plates.most_common(1)[0][0] if plates else ""


def _compact(data: Any) -> str:
    return json.dumps(data, separators=(",", ":"))


# --- ZIP files ---


def write_zip(project: Project) -> bytes:
    state = project.to_dict(signals=False)
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as archive:
        archive.writestr(ABOUT, ABOUT_TEXT)
        calls = project.calls()
        if calls:
            # The mark at the start tells Excel that names can have accents.
            table = "\ufeff" + review_table(calls).to_csv(index=False)
            archive.writestr(GENOTYPES, table)
        for number, (saved, sample) in enumerate(
            zip(state["samples"], project.samples.values()), 1
        ):
            if sample.trace:
                saved["trace_file"] = f"traces/{number:04d}.json"
                archive.writestr(
                    saved["trace_file"], _compact(sample.trace.signals_to_dict())
                )
        archive.writestr(PROJECT, _compact(state))
    return buffer.getvalue()


def is_project_zip(file: BinaryIO) -> bool:
    file.seek(0)
    try:
        with zipfile.ZipFile(file) as archive:
            return PROJECT in archive.namelist()
    except zipfile.BadZipFile:
        return False


def read_zip(file: BinaryIO) -> dict[str, Any]:
    """The saved project, for `Project.from_dict`."""
    file.seek(0)
    with zipfile.ZipFile(file) as archive:
        _check_size(archive)
        state = json.loads(archive.read(PROJECT))
        if not isinstance(state, dict):
            raise ValueError("it does not hold a project.")
        traces = {}
        for name in trace_files(state):
            if not TRACE.fullmatch(name):
                raise ValueError(f"it points to a file it should not: {name}")
            traces[name] = as_arrays(json.loads(archive.read(name)))
    return with_traces(state, traces)


def traces_in_zip(file: BinaryIO) -> list[BinaryIO]:
    """The .fsa files in any other ZIP file, such as a folder from the instrument."""
    found: list[BinaryIO] = []
    file.seek(0)
    with zipfile.ZipFile(file) as archive:
        _check_size(archive)
        for name in archive.namelist():
            # Macs add hidden copies, whose names start with a dot.
            if Path(name).suffix.lower() == ".fsa" and Path(name).name[0] != ".":
                trace = io.BytesIO(archive.read(name))
                trace.name = Path(name).name
                found.append(trace)
    return found


def _check_size(archive: zipfile.ZipFile) -> None:
    if sum(member.file_size for member in archive.infolist()) > MOST_BYTES:
        raise ValueError("it is too large to unpack.")


# --- Autosave ---


def pack(data: Any) -> str:
    """Compressed text, which is what a browser can keep."""
    return base64.b64encode(gzip.compress(_compact(data).encode(), 5)).decode()


def unpack(text: str) -> Any:
    # Read no further than allowed, whatever the text claims to hold.
    with gzip.GzipFile(fileobj=io.BytesIO(base64.b64decode(text))) as file:
        data = file.read(MOST_BYTES + 1)
    if len(data) > MOST_BYTES:
        raise ValueError("it is too large to unpack.")
    return json.loads(data)


@dataclass
class Autosave:
    """One session's unsaved work. Says what to store, and leaves the storing to others.

    Traces are nearly all of the data and hardly ever change, so each is stored once.
    """

    session: str
    # Stored traces. Their sizes tell if a trace was sized again.
    stored: dict[str, tuple[np.ndarray, str]] = field(default_factory=dict)
    last_number: int = 0
    _sent: dict[str, tuple[np.ndarray, str]] = field(default_factory=dict)

    def next_part(self, project: Project, changes: int) -> dict[str, Any]:
        """Some traces that are not stored yet or, once all are, the project itself."""
        traces: dict[str, str] = {}
        size = 0
        self._sent = {}
        for sample_id, sample in project.samples.items():
            trace = sample.trace
            if trace is None or self._is_stored(sample_id, trace):
                continue
            if size > PART_SIZE:
                return {"traces": traces}
            self.last_number += 1
            name = f"traces/{self.last_number:04d}.json"
            traces[name] = pack(trace.signals_to_dict())
            size += len(traces[name])
            self._sent[sample_id] = (trace.measured_sizes, name)

        names = {i: name for i, (_, name) in (self.stored | self._sent).items()}
        state = project.to_dict(signals=False)
        for saved, sample_id in zip(state["samples"], project.samples):
            if saved["fsa_data"]:
                saved["trace_file"] = names[sample_id]
        info = {
            "name": project.name or suggest_name(project),
            "files": len(project.samples),
            "changes": changes,
        }
        keep = [names[i] for i, s in project.samples.items() if s.trace]
        return {"traces": traces, "state": pack(state), "info": info, "keep": keep}

    def _is_stored(self, sample_id: str, trace: Trace) -> bool:
        before = self.stored.get(sample_id)
        return before is not None and before[0] is trace.measured_sizes

    def confirm(self) -> None:
        """The last part arrived."""
        self.stored |= self._sent
        self._sent = {}

    def adopt(self, state: Mapping[str, Any], project: Project) -> None:
        """Go on with work that was just opened, whose traces are stored already."""
        for saved, (sample_id, sample) in zip(
            state["samples"], project.samples.items()
        ):
            name = saved.get("trace_file")
            if name and sample.trace:
                self.stored[sample_id] = (sample.trace.measured_sizes, name)
                self.last_number = max(self.last_number, int(re.sub(r"\D", "", name)))


def trace_files(state: Mapping[str, Any]) -> list[str]:
    return [s["trace_file"] for s in state.get("samples", []) if s.get("trace_file")]


def with_traces(
    state: Mapping[str, Any], traces: Mapping[str, Mapping[str, Any]]
) -> dict[str, Any]:
    """The saved project, for `Project.from_dict`."""
    samples = []
    for sample in state.get("samples", []):
        name = sample.get("trace_file")
        if name and sample.get("fsa_data"):
            sample = sample | {"fsa_data": sample["fsa_data"] | traces[name]}
        samples.append(sample)
    return {**state, "samples": samples}


def as_arrays(signals: Mapping[str, Any]) -> dict[str, Any]:
    """Lists of numbers take ten times the memory of arrays."""
    return {
        "smap": np.array(signals["smap"], dtype=float),
        "channels": {
            dye: np.array(values, dtype=float)
            for dye, values in signals["channels"].items()
        },
    }
