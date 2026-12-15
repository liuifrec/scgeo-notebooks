"""Real IPython display/error capture without opening kernel sockets."""
from __future__ import annotations

import base64
from datetime import datetime
import os
from pathlib import Path
import sys

import nbformat
import pytest
from IPython.core.interactiveshell import InteractiveShell

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import execute_gse211713_communication as runner


PNG_BASE64 = (
    "iVBORw0KGgoAAAANSUhEUgAAAAEAAAABCAYAAAAfFcSJAAAADUlEQVQIHWP4z8DwHwAFgAI/"
    "ScLbtAAAAABJRU5ErkJggg=="
)


@pytest.fixture(autouse=True)
def isolated_shell_and_root(tmp_path, monkeypatch):
    # Reset user variables between probes while retaining the active singleton
    # that IPython's display() and capture_output() resolve.
    shell = InteractiveShell.instance()
    shell.reset(new_session=True)
    root = tmp_path / "application"
    root.mkdir()
    monkeypatch.setattr(runner, "ROOT", root)
    yield
    shell.reset(new_session=True)


def notebook(*cells):
    return nbformat.v4.new_notebook(cells=list(cells))


def test_inprocess_preserves_actual_html_and_png_and_roundtrips():
    source = (
        "import base64\n"
        "from IPython.display import display, HTML, Image\n"
        "display(HTML('<strong>real HTML display</strong>'))\n"
        f"display(Image(data=base64.b64decode({PNG_BASE64!r}), format='png'))\n"
    )
    nb = notebook(nbformat.v4.new_code_cell(source))
    runner.execute_inprocess(nb, {})
    # Serialization matters: these must remain notebook MIME bundles, not
    # console strings such as '<IPython.core.display.Image object>'.
    restored = nbformat.reads(nbformat.writes(nb), as_version=4)
    outputs = restored.cells[0].outputs
    html = [o for o in outputs if "text/html" in o.get("data", {})]
    png = [o for o in outputs if "image/png" in o.get("data", {})]
    assert len(html) == len(png) == 1
    assert html[0].output_type == png[0].output_type == "display_data"
    assert html[0].data["text/html"] == "<strong>real HTML display</strong>"
    assert base64.b64decode(png[0].data["image/png"]) == base64.b64decode(PNG_BASE64)


def test_explicit_displays_remain_between_their_stream_messages():
    nb = notebook(nbformat.v4.new_code_cell(
        "import sys\n"
        "from IPython.display import display, HTML\n"
        "print('before display')\n"
        "display(HTML('<b>first display</b>'))\n"
        "print('between displays', file=sys.stderr)\n"
        "display(HTML('<b>second display</b>'))\n"
        "print('after display')\n"
    ))
    runner.execute_inprocess(nb, {})
    outputs = nb.cells[0].outputs
    assert [o.output_type for o in outputs] == [
        "stream", "display_data", "stream", "display_data", "stream",
    ]
    assert [outputs[i].name for i in (0, 2, 4)] == ["stdout", "stderr", "stdout"]
    assert outputs[0].text == "before display\n"
    assert outputs[1].data["text/html"] == "<b>first display</b>"
    assert outputs[2].text == "between displays\n"
    assert outputs[3].data["text/html"] == "<b>second display</b>"
    assert outputs[4].text == "after display\n"


def test_execution_counts_shared_state_timing_and_stale_output_removal():
    first = nbformat.v4.new_code_cell("shared_result = 7\nprint('first cell')")
    first.outputs = [nbformat.v4.new_output("stream", name="stdout", text="stale output")]
    middle = nbformat.v4.new_markdown_cell("Narrative is not an execution unit.")
    second = nbformat.v4.new_code_cell("print(shared_result * 6)")
    nb = notebook(first, middle, second)
    runner.execute_inprocess(nb, {})
    code = [c for c in nb.cells if c.cell_type == "code"]
    assert [c.execution_count for c in code] == [1, 2]
    assert "stale output" not in nbformat.writes(nb)
    assert any("42" in o.get("text", "") for o in second.outputs)
    for cell in code:
        metadata = cell.metadata["execution"]
        assert metadata["engine"] == "ipython-inprocess"
        start = datetime.fromisoformat(metadata["started"])
        finish = datetime.fromisoformat(metadata["completed"])
        assert start.tzinfo is not None and finish >= start
        assert not any(o.output_type == "error" for o in cell.outputs)
    assert middle.source == "Narrative is not an execution unit."


def test_success_restores_working_directory_and_environment(tmp_path, monkeypatch):
    original_cwd = Path.cwd()
    monkeypatch.setenv("SCGEO_EXECUTOR_REVIEW_EXISTING", "outside")
    monkeypatch.delenv("SCGEO_EXECUTOR_REVIEW_NEW", raising=False)
    nb = notebook(nbformat.v4.new_code_cell(
        "import os\nfrom pathlib import Path\n"
        f"assert Path.cwd() == Path({str(runner.ROOT)!r})\n"
        "assert os.environ['SCGEO_EXECUTOR_REVIEW_EXISTING'] == 'inside'\n"
        "os.environ['SCGEO_EXECUTOR_REVIEW_NEW'] = 'created inside cell'\n"
        f"os.chdir({str(tmp_path)!r})\n"
    ))
    runner.execute_inprocess(nb, {"SCGEO_EXECUTOR_REVIEW_EXISTING": "inside"})
    assert Path.cwd() == original_cwd
    assert os.environ["SCGEO_EXECUTOR_REVIEW_EXISTING"] == "outside"
    assert "SCGEO_EXECUTOR_REVIEW_NEW" not in os.environ


@pytest.mark.parametrize("failure, expected", [
    ("raise ValueError('intentional execution failure')", ValueError),
    ("if:", SyntaxError),
])
def test_errors_are_saved_propagated_and_stop_later_cells(failure, expected, monkeypatch):
    original_cwd = Path.cwd()
    monkeypatch.setenv("SCGEO_EXECUTOR_REVIEW_EXISTING", "outside")
    first = nbformat.v4.new_code_cell("print('completed predecessor')")
    failed = nbformat.v4.new_code_cell(failure)
    unexecuted = nbformat.v4.new_code_cell("raise AssertionError('must never execute')")
    nb = notebook(first, failed, unexecuted)
    with pytest.raises(RuntimeError, match="Notebook code cell 2 failed") as error:
        runner.execute_inprocess(nb, {"SCGEO_EXECUTOR_REVIEW_EXISTING": "inside"})
    assert isinstance(error.value.__cause__, expected)
    errors = [o for o in failed.outputs if o.output_type == "error"]
    assert len(errors) == 1
    assert errors[0].ename == expected.__name__
    assert errors[0].evalue and errors[0].traceback
    assert failed.execution_count == 2
    assert "completed" in failed.metadata["execution"]
    assert unexecuted.execution_count is None and unexecuted.outputs == []
    assert first.execution_count == 1
    assert Path.cwd() == original_cwd
    assert os.environ["SCGEO_EXECUTOR_REVIEW_EXISTING"] == "outside"
