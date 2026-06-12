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
    assert [tab.label for tab in app.tabs] == ["Mutation", "De Novo", "Benchmark"]


def test_streamlit_mutation_demo_runs():
    app = AppTest.from_file(str(PROJECT_ROOT / "app.py")).run(timeout=30)
    app.button[0].click().run(timeout=60)
    assert not app.exception
    assert any(metric.label == "Candidates" for metric in app.metric)
    assert app.dataframe


def test_streamlit_denovo_demo_runs():
    app = AppTest.from_file(str(PROJECT_ROOT / "app.py")).run(timeout=30)
    app.button[1].click().run(timeout=60)
    assert not app.exception
    assert any("Motif validated" in item.value for item in app.success)
