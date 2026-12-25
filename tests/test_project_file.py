"""Saving, opening and autosaving projects."""

import io
import json
import zipfile
from pathlib import Path
from typing import Any

import pytest
import streamlit as st
from helpers import APP, button, make_marker, open_page, project_in, traced_sample
from streamlit.testing.v1 import AppTest

from fla_pipeline import project_file, review
from fla_pipeline.project import Project
from fla_pipeline.project_file import (
    Autosave,
    file_name,
    is_project_zip,
    read_zip,
    suggest_name,
    traces_in_zip,
    write_zip,
)
from interface.components import autosave, files


def example() -> Project:
    project = Project(
        {n: traced_sample(n, {104: 9_000, 110: 8_000}) for n in ("a", "../b/é")},
        [make_marker()],
        name="Plate 1",
    )
    project.call_all()
    for sample in project.samples.values():
        assert sample.trace is not None
        sample.trace.plate = "Plate_1"
    first = next(iter(project.samples.values()))
    assert first.marker_results is not None
    review.record_review(first.marker_results["A"], [104, 104], "Erick")
    return project


def packed(files: dict[str, bytes]) -> io.BytesIO:
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w") as archive:
        for name, data in files.items():
            archive.writestr(name, data)
    return buffer


# --- ZIP files ---


def test_a_zip_holds_everything() -> None:
    project = example()
    file = io.BytesIO(write_zip(project))
    restored = Project.from_dict(read_zip(file))

    assert is_project_zip(file)
    assert json.loads(restored.to_json()) == json.loads(project.to_json())
    assert restored.name == "Plate 1"


def test_a_zip_can_be_read_without_flare() -> None:
    with zipfile.ZipFile(io.BytesIO(write_zip(example()))) as archive:
        names = archive.namelist()
        table = archive.read("genotypes.csv").decode("utf-8-sig")
    # Samples can have any name, so files inside are numbered.
    assert set(names) == {
        "about.txt",
        "genotypes.csv",
        "project.json",
        "traces/0001.json",
        "traces/0002.json",
    }
    assert "104/104" in table and "é" in table


def test_a_project_without_samples_or_calls_can_be_saved() -> None:
    project = Project(markers=[make_marker()])
    restored = Project.from_dict(read_zip(io.BytesIO(write_zip(project))))
    assert [m.marker for m in restored.markers] == ["A"]


def test_a_zip_cannot_point_outside_itself() -> None:
    state = json.dumps(
        {"samples": [{"fsa_data": {"name": "x"}, "trace_file": "../secret"}]}
    )
    with pytest.raises(ValueError, match="should not"):
        read_zip(packed({"project.json": state.encode()}))


def test_a_zip_that_unpacks_too_large_is_refused(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(project_file, "MOST_BYTES", 10)
    with pytest.raises(ValueError, match="too large"):
        read_zip(packed({"project.json": b"x" * 11}))


def test_a_zip_of_traces() -> None:
    file = packed(
        {"Plate/3_POOL1.fsa": b"1", "Plate/3.fsa.csv": b"2", "Plate/._3.fsa": b"3"}
    )
    assert not is_project_zip(file)
    assert [t.name for t in traces_in_zip(file)] == ["3_POOL1.fsa"]


@pytest.mark.parametrize(
    ("name", "expected"),
    [
        ("BBM FLA2", "BBM FLA2.zip"),
        ("a/b: c?", "a_b_ c_.zip"),
        (" .. ", "project.zip"),
    ],
)
def test_file_names(name: str, expected: str) -> None:
    assert file_name(name) == expected


def test_the_plate_names_the_project() -> None:
    assert suggest_name(example()) == "Plate_1"
    assert suggest_name(Project()) == ""


# --- Autosave ---


class Browser:
    """Answers the app like autosave.js does, but keeps everything in a dictionary."""

    def __init__(self) -> None:
        self.saves: dict[str, dict[str, Any]] = {}
        self.traces: dict[tuple[str, str], str] = {}
        self.commands: list[str] = []
        self.broken = False

    def do(self, command: dict[str, Any]) -> Any:
        self.commands.append(command["do"])
        session = command.get("session", "")
        if command["do"] == "save":
            for name, text in command["traces"].items():
                self.traces[session, name] = text
            if "state" in command:
                info = {**command["info"], "session": session, "time": "today"}
                self.saves[session] = {"state": command["state"], "info": info}
                for key in list(self.traces):
                    if key[0] == session and key[1] not in command["keep"]:
                        del self.traces[key]
        elif command["do"] == "list":
            return [save["info"] for save in self.saves.values()]
        elif command["do"] == "state":
            return self.saves[session]["state"]
        elif command["do"] == "traces":
            return {n: self.traces.get((session, n), "") for n in command["names"]}
        elif command["do"] == "remove":
            self.saves.pop(session, None)
            for key in [k for k in self.traces if k[0] == session]:
                del self.traces[key]
        return None

    def mount(self, *, data: Any, on_reply_change: Any, **_: Any) -> None:
        if data:
            reply = {"id": data["id"]}
            if self.broken:
                reply["error"] = "no room"
            else:
                reply["result"] = self.do(json.loads(json.dumps(data)))
            st.session_state["autosave"] = {"reply": reply}
            on_reply_change()
            st.rerun()


@pytest.fixture
def browser(monkeypatch: pytest.MonkeyPatch) -> Browser:
    found = Browser()
    monkeypatch.setattr(autosave, "_component", found.mount)
    return found


def test_only_traces_that_changed_are_sent_again() -> None:
    project, saver = example(), Autosave("s")
    first = saver.next_part(project, 1)
    saver.confirm()
    again = saver.next_part(project, 2)
    assert len(first["traces"]) == 2 and again["traces"] == {}

    trace = project.samples["a"].trace
    assert trace is not None
    trace.measured_sizes = trace.measured_sizes + 1
    trace.shift_sizes(0.0)
    del project.samples["../b/é"]
    last = saver.next_part(project, 3)
    assert list(last["traces"]) == last["keep"] == ["traces/0003.json"]


def test_many_traces_go_in_parts(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(project_file, "PART_SIZE", 10)
    project, saver = example(), Autosave("s")
    first = saver.next_part(project, 1)
    assert len(first["traces"]) == 1 and "state" not in first
    # A part that was not confirmed is sent again.
    assert len(saver.next_part(project, 1)["traces"]) == 1
    saver.confirm()
    assert "state" in saver.next_part(project, 1)


def changed_app() -> AppTest:
    app = AppTest.from_file(APP, default_timeout=60)
    app.session_state["project"] = example()
    app.session_state["unsaved_changes"] = 2
    app.run()
    assert not app.exception
    return app


def start_page() -> AppTest:
    app = AppTest.from_file(APP, default_timeout=60).run()
    assert not app.exception
    return app


def offered(app: AppTest) -> str:
    return " ".join(e.value for e in app.text)


@pytest.mark.parametrize("part_size", [10, 4_000_000])
def test_work_can_be_continued_in_the_same_browser(
    browser: Browser, monkeypatch: pytest.MonkeyPatch, part_size: int
) -> None:
    monkeypatch.setattr(project_file, "PART_SIZE", part_size)
    before = json.loads(project_in(changed_app()).to_json())
    app = start_page()
    assert "Plate 1, 2 files, today" in offered(app)

    button(app, "Continue").click().run()
    assert not app.exception
    assert json.loads(project_in(app).to_json()) == before
    assert app.session_state["unsaved_changes"] == 2

    # It goes on in the same place, without sending the traces again.
    traces = dict(browser.traces)
    app.session_state["unsaved_changes"] = 3
    app.run()
    (save,) = browser.saves.values()
    assert save["info"]["changes"] == 3
    assert browser.traces == traces


def test_discarding_unsaved_work(browser: Browser) -> None:
    changed_app()
    app = start_page()
    button(app, "Discard").click().run()
    assert offered(app) == ""
    assert not browser.saves and not browser.traces


@pytest.mark.parametrize("how", ["save", "clear"])
def test_nothing_is_left_behind_on_purpose(browser: Browser, how: str) -> None:
    app = changed_app()
    assert browser.saves
    if how == "save":
        app.session_state["unsaved_changes"] = 0
        app.run()
    else:
        app.button(key="rail_clear").click().run()
        app.button(key="confirm_clear").click().run()
    assert not app.exception
    assert not browser.saves and not browser.traces


def test_damaged_work_is_explained(browser: Browser) -> None:
    changed_app()
    for key in browser.traces:
        browser.traces[key] = ""
    app = start_page()
    button(app, "Continue").click().run()
    assert not app.exception
    assert "could not be opened" in " ".join(w.value for w in app.warning)


def test_a_browser_that_keeps_nothing_is_only_told_once(browser: Browser) -> None:
    browser.broken = True
    app = changed_app()
    assert "save often" in " ".join(t.value for t in app.toast)
    app.session_state["unsaved_changes"] = 5
    app.run()
    assert not app.exception and not app.toast


def test_nothing_is_written_on_the_server(browser: Browser) -> None:
    before = {p for p in Path.home().iterdir()}
    changed_app()
    assert {p for p in Path.home().iterdir()} == before


# --- In the app ---


def test_a_saved_zip_can_be_dropped_on_the_start_page() -> None:
    app = open_page("traces")
    app.file_uploader[0].upload("Plate 1.zip", write_zip(example()), "application/zip")
    app.run()

    assert not app.exception
    assert project_in(app).name == "Plate 1"
    assert len(project_in(app).samples) == 2


def test_a_large_project_suggests_an_own_computer(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    trace = traced_sample("x", {104: 9_000}).trace
    monkeypatch.setattr(files, "load_fsa", lambda file: trace)
    monkeypatch.setattr(files, "MANY_FILES", 0)
    app = open_page("traces")
    app.file_uploader[0].upload("x.fsa", b"x", "application/octet-stream").run()
    assert "on your own computer" in " ".join(w.value for w in app.warning)


def test_a_zip_without_anything_useful_is_explained() -> None:
    app = open_page("traces")
    data = packed({"notes.txt": b"x"}).getvalue()
    app.file_uploader[0].upload("notes.zip", data, "application/zip")
    app.run()

    assert not app.exception
    assert "no project and no .fsa files" in " ".join(w.value for w in app.warning)


def test_save_asks_for_a_name_once() -> None:
    project = example()
    project.name = ""
    app = open_page("samples", project=project)
    app.button(key="rail_save").click().run()
    assert app.text_input(key="name").value == "Plate_1"

    project.name = "Mine"
    app = open_page("samples", project=project)
    assert "Mine" in [s.value for s in app.subheader]
    assert not [b for b in app.button if b.key == "rail_save"]  # downloads at once
