"""Render the desktop shell offscreen and save one screenshot per navigation area.

Usage: QT_QPA_PLATFORM=offscreen python scripts/development/ui_screenshots.py [OUT_DIR]
Builds a throwaway demo project, so the screenshots always show current behaviour.
"""

from __future__ import annotations

import os
import sys
import tempfile
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtWidgets import QApplication

from vitalis.app.main import main as cli


def capture(out_dir: Path) -> list[Path]:
    from vitalis.ui.main_window import NAVIGATION, MainWindow

    app = QApplication.instance() or QApplication(sys.argv)
    with tempfile.TemporaryDirectory() as tmp:
        project = Path(tmp) / "demo"
        cli(["demo", str(project), "--replicates", "5"])
        window = MainWindow()
        window.resize(1400, 860)
        window.open_project(project)
        window.show()
        app.processEvents()
        saved = []
        for name in NAVIGATION:
            window.go(name)
            if name == "Discover":
                d = window.discover
                box = d.experiment_box
                box.setCurrentIndex(box.findText("Catalytic rate doubling"))
                d.variable_box.setCurrentText("P")
                d.observable.setText("final:P")
                d.compare()
                d.inspect_curve("kcat x2")
            app.processEvents()
            path = out_dir / f"{name.lower()}.png"
            window.grab().save(str(path))
            saved.append(path)
        # cell-population experiment: population series plus the per-cell view
        window.go("Discover")
        d = window.discover
        d.experiment_box.setCurrentIndex(
            d.experiment_box.findText("Energy metabolism and population fate")
        )
        d.variable_box.setCurrentText("Cells.count")
        d.detail_tabs.setCurrentIndex(d.cells_tab_index)
        d.cell_variable.setCurrentText("Cell.volume")
        d.cell_time.setValue(int(d.cell_time.maximum() * 0.2))
        d.inspect_curve("impaired glycolysis")
        app.processEvents()
        path = out_dir / "cells.png"
        window.grab().save(str(path))
        saved.append(path)
        window.close()
    return saved


if __name__ == "__main__":
    out = Path(sys.argv[1] if len(sys.argv) > 1 else "docs/images")
    out.mkdir(parents=True, exist_ok=True)
    for p in capture(out):
        print(p)
