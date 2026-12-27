"""The app in a real browser, for what only happens there: pointing, dragging, saving.

They need a browser once: `playwright install chromium`. Without one they are skipped,
except on GitHub, where a missing browser is an error.
"""

import os
import re
import socket
import subprocess
import sys
import time
from collections.abc import Iterator
from pathlib import Path
from urllib.request import urlopen

import pytest

sync_api = pytest.importorskip("playwright.sync_api")
from playwright.sync_api import Browser, Locator, Page, expect  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
WAIT = 30_000  # ms, for the slow computers of GitHub


@pytest.fixture(scope="module")
def address() -> Iterator[str]:
    """The app, running on a free port."""
    with socket.socket() as free:
        free.bind(("127.0.0.1", 0))
        port = free.getsockname()[1]
    command = [sys.executable, "-m", "streamlit", "run", "streamlit_app.py"]
    options = [f"--server.port={port}", "--server.headless=true"]
    server = subprocess.Popen(
        [*command, *options, "--browser.gatherUsageStats=false"],
        cwd=ROOT,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    url = f"http://127.0.0.1:{port}"
    try:
        for _ in range(120):
            try:
                urlopen(f"{url}/_stcore/health", timeout=1)
                break
            except OSError:
                time.sleep(0.5)
        else:
            pytest.fail("The app did not start.")
        yield url
    finally:
        server.terminate()
        server.wait(10)


@pytest.fixture(scope="module")
def browser() -> Iterator[Browser]:
    with sync_api.sync_playwright() as playwright:
        try:
            opened = playwright.chromium.launch()
        except sync_api.Error:
            if os.environ.get("CI"):
                raise
            pytest.skip("No browser: run `playwright install chromium` once.")
        yield opened
        opened.close()


@pytest.fixture
def page(browser: Browser, address: str) -> Iterator[Page]:
    """The start page. Any error in our scripts fails the test."""
    context = browser.new_context(viewport={"width": 1366, "height": 1000})
    context.set_default_timeout(WAIT)
    page = context.new_page()
    errors: list[str] = []
    page.on("pageerror", lambda error: errors.append(str(error)))
    page.goto(address)
    yield page
    context.close()
    assert not errors


@pytest.fixture
def example(page: Page) -> Page:
    page.get_by_role("button", name="Try an example").click()
    expect(page.locator(".fl-canvas")).to_be_visible(timeout=WAIT)
    return page


def go(page: Page, name: str) -> None:
    page.get_by_role("link", name=name).click()


def picture(page: Page) -> Locator:
    """The first of our own plots on this page, once nothing can move it any more.

    Streamlit loads some fields when they are first needed. Until then it shows something
    less tall in their place, so what is below them moves when they arrive.
    """
    found = page.locator(".fl-picture").first
    expect(found.locator("svg")).to_be_visible(timeout=WAIT)
    expect(page.get_by_test_id("stSkeleton")).to_have_count(0, timeout=WAIT)
    return found


def center(shape: Locator) -> tuple[float, float]:
    shape.scroll_into_view_if_needed()
    box = shape.bounding_box()
    assert box
    return box["x"] + box["width"] / 2, box["y"] + box["height"] / 2


def saved(page: Page, kind: str) -> bytes:
    """What "Export figure" downloads."""
    page.get_by_role("button", name="Export figure").first.click()
    with page.expect_download() as download:
        page.locator(".fl-save:visible .fl-item").filter(has_text=kind).first.click()
    return Path(download.value.path()).read_bytes()


def test_the_trace_viewer_goes_through_samples_and_saves_a_figure(
    example: Page,
) -> None:
    expect(example.get_by_text("1 of 42")).to_be_visible()
    example.get_by_role("button", name="Next sample").click()
    expect(example.get_by_text("2 of 42")).to_be_visible(timeout=WAIT)
    assert b"<svg" in saved(example, "SVG")
    assert saved(example, "PNG").startswith(b"\x89PNG")


def test_a_sample_on_the_map_opens_its_trace(example: Page) -> None:
    go(example, "Results")
    plot = picture(example)
    example.mouse.move(*center(plot.locator("path").first))
    card = example.locator(".fl-card").first
    expect(card).to_be_visible()
    name = card.locator("strong").inner_text()
    example.mouse.down()
    example.mouse.up()
    expect(example.locator(".fl-canvas")).to_be_visible(timeout=WAIT)
    expect(example.get_by_role("combobox", name="Sample")).to_have_value(name)


def test_samples_in_a_box_on_the_map_are_compared(example: Page) -> None:
    go(example, "Results")
    plot = picture(example)
    plot.scroll_into_view_if_needed()
    box = plot.bounding_box()
    assert box
    example.mouse.move(box["x"] + 75, box["y"] + 20)
    example.mouse.down()
    example.mouse.move(box["x"] + 300, box["y"] + box["height"] - 60, steps=5)
    example.mouse.up()
    chosen = example.locator(".fl-chosen")
    expect(chosen).to_contain_text("samples")
    count = int(chosen.locator("strong").inner_text().split()[0])
    assert 1 < count < 39
    example.get_by_role("button", name="Compare traces").click()
    expect(example.locator(".fl-picked")).to_contain_text(str(count), timeout=WAIT)


def test_a_branch_of_the_tree_can_be_kept(example: Page) -> None:
    go(example, "Results")
    picture(example)
    example.get_by_text("Tree", exact=True).click()
    # The map can still be there for a moment.
    expect(example.locator(".fl-chosen")).to_have_text(
        [re.compile("or a branch")], timeout=WAIT
    )
    plot = picture(example)
    plot.focus()
    for _ in range(45):  # past the 39 samples come the branches
        plot.press("ArrowDown")
    plot.press("Enter")
    expect(example.locator(".fl-chosen strong")).to_contain_text("samples")
    plot.press("Escape")
    expect(example.locator(".fl-chosen")).to_contain_text("Click a sample")
    assert b"Distance" in saved(example, "SVG")


def test_the_plot_of_peaks_shows_a_trace_and_what_is_outside(example: Page) -> None:
    go(example, "Markers")
    plot = picture(example)
    example.mouse.move(*center(plot.locator("path").last))
    expect(example.locator(".fl-card svg").first).to_be_visible()
    outside = example.locator(".fl-outside")
    expect(outside).to_contain_text("187 in Lake-04")
    outside.click()
    expect(outside).to_have_count(0)


def test_a_narrow_window_cuts_nothing_off(example: Page) -> None:
    example.set_viewport_size({"width": 820, "height": 1000})
    go(example, "Results")
    numbers = picture(example).locator("text").all_text_contents()
    assert {"-0.2", "0", "0.2"} <= set(numbers)
    go(example, "Markers")
    fields = example.locator(".st-key-marker-fields")
    expect(fields.get_by_label("Repeat (bp)")).to_be_visible(timeout=WAIT)
    for column in fields.get_by_test_id("stColumn").all():
        box = column.bounding_box()
        assert box and box["width"] >= 118


def test_unsaved_work_can_be_continued(example: Page) -> None:
    go(example, "Markers")
    repeat = example.get_by_label("Repeat (bp)")
    repeat.fill("4")
    repeat.press("Enter")
    expect(example.get_by_label("Name", exact=True)).to_have_value("Ex01")
    example.wait_for_timeout(5000)
    example.reload()
    expect(example.get_by_text("Continue where you left off?")).to_be_visible(
        timeout=WAIT
    )
    example.get_by_role("button", name="Continue").click()
    expect(example.locator(".fl-canvas")).to_be_visible(timeout=WAIT)
    go(example, "Markers")
    expect(example.get_by_label("Repeat (bp)")).to_have_value("4", timeout=WAIT)


def test_a_call_can_be_accepted_in_the_gallery(example: Page) -> None:
    example.get_by_role("button", name="Gallery").click()
    accept = example.get_by_role("button", name=re.compile("^Accept.*:"))
    expect(accept.first).to_be_visible(timeout=WAIT)
    waiting = accept.count()
    accept.first.click()
    expect(accept).to_have_count(waiting - 1, timeout=WAIT)
    example.get_by_role("button", name="Undo", exact=True).click()
    expect(accept).to_have_count(waiting, timeout=WAIT)


def test_only_the_traces_in_a_folder_are_added(page: Page, tmp_path: Path) -> None:
    """These are not real traces, so FLAre says which ones it could not read."""
    for name in ("one.fsa", "two.fsa", "notes.txt"):
        (tmp_path / name).write_text("not a trace", encoding="utf-8")
    folder = page.locator(".st-key-start-folder input[type=file]")
    folder.set_input_files(tmp_path)
    expect(page.get_by_text("two.fsa").first).to_be_visible(timeout=WAIT)
    expect(page.get_by_text("notes.txt")).to_have_count(0)


def test_the_results_are_in_tabs_and_a_marker_can_be_clicked(example: Page) -> None:
    go(example, "Results")
    picture(example)
    example.get_by_role("tab", name="Markers").click()
    expect(example.get_by_text("Ex04: allele frequencies")).to_be_visible(timeout=WAIT)
    table = example.get_by_test_id("stDataFrame").filter(visible=True).first
    box = table.bounding_box()
    assert box
    # Two rows of headings and two rows of markers, 35 px each.
    example.mouse.click(box["x"] + 100, box["y"] + 35 * 3.5)
    expect(example.get_by_text("Ex02: allele frequencies")).to_be_visible(timeout=WAIT)
    go(example, "Samples")
    expect(example.get_by_role("tab", name="Map and tree")).to_have_count(
        0, timeout=WAIT
    )
    go(example, "Results")
    expect(example.get_by_text("Ex02: allele frequencies")).to_be_visible(timeout=WAIT)
    example.get_by_role("tab", name="Map and tree").click()
    picture(example)
