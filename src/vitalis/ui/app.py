"""GUI entry point: ``vitalis gui [project]``."""

from __future__ import annotations

import sys
from pathlib import Path


def run_gui(project: Path | str | None = None) -> int:
    try:
        from PySide6.QtWidgets import QApplication
    except ImportError:  # pragma: no cover - depends on installation
        print("The desktop UI needs PySide6: pip install 'vitalis[ui]'", file=sys.stderr)
        return 2
    from vitalis.ui.main_window import MainWindow

    app = QApplication.instance() or QApplication(sys.argv)
    app.setApplicationName("VITALIS")
    window = MainWindow()
    if project is not None:
        window.open_project(project)
    window.show()
    return int(app.exec())


def main() -> int:
    return run_gui(sys.argv[1] if len(sys.argv) > 1 else None)


if __name__ == "__main__":
    raise SystemExit(main())
