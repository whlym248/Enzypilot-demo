import os
import subprocess
import sys
from pathlib import Path

from streamlit.testing.v1 import AppTest

from enzypilot.cli import main
from enzypilot.doctor import collect_diagnostics


PROJECT_ROOT = Path(__file__).resolve().parents[1]


def test_doctor_reports_core_sections(capsys):
    data = collect_diagnostics()
    assert data["enzypilot_version"] == "0.4.0"
    assert "python" in data
    assert "packages" in data
    assert "external_tools" in data
    assert main(["doctor"]) == 0
    assert "EnzyPilot doctor" in capsys.readouterr().out


def test_cli_help_survives_gbk_console():
    environment = dict(os.environ)
    environment["PYTHONIOENCODING"] = "gbk"
    completed = subprocess.run(
        [sys.executable, "-m", "enzypilot", "run", "--help"],
        cwd=PROJECT_ROOT,
        env=environment,
        capture_output=True,
        check=False,
    )
    assert completed.returncode == 0
    assert b"scoring-version" in completed.stdout


def test_streamlit_app_has_three_workflows():
    app = AppTest.from_file(str(PROJECT_ROOT / "app.py")).run(timeout=30)
    assert not app.exception
    assert [tab.label for tab in app.tabs] == ["Plan", "Evidence", "Experimental"]


def _button(app, label):
    return next(item for item in app.button if item.label == label)


def test_streamlit_mutation_demo_runs():
    app = AppTest.from_file(str(PROJECT_ROOT / "app.py")).run(timeout=30)
    _button(app, "Run mutation analysis").click().run(timeout=60)
    assert not app.exception
    assert any(metric.label == "Candidates" for metric in app.metric)
    assert app.dataframe


def test_streamlit_hides_stale_mutation_result_after_input_change():
    app = AppTest.from_file(str(PROJECT_ROOT / "app.py")).run(timeout=30)
    _button(app, "Run mutation analysis").click().run(timeout=60)
    active_site = next(
        item
        for item in app.text_input
        if item.label == "Protected active-site residues"
    )
    active_site.set_value("SER160,ASP206,HIS237,ALA161").run(timeout=30)
    assert any("Inputs changed" in item.value for item in app.warning)
    assert not any(metric.label == "Candidates" for metric in app.metric)


def test_streamlit_denovo_demo_runs():
    app = AppTest.from_file(str(PROJECT_ROOT / "app.py")).run(timeout=30)
    _button(app, "Validate motif and generate plan").click().run(timeout=60)
    assert not app.exception
    assert any("Motif validated" in item.value for item in app.info)
    assert any("ProteinMPNN is blocked" in item.value for item in app.warning)
