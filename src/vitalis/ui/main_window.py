"""Main window: navigation, workspaces, inspector dock, project menu."""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import Qt
from PySide6.QtGui import QAction, QCloseEvent, QKeySequence
from PySide6.QtWidgets import (
    QDockWidget,
    QFileDialog,
    QHBoxLayout,
    QInputDialog,
    QListWidget,
    QMainWindow,
    QMessageBox,
    QStackedWidget,
    QWidget,
)

from vitalis import __version__
from vitalis.ui.inspector import InspectorPanel
from vitalis.ui.state import AppState
from vitalis.ui.workspaces.construct import ConstructWorkspace
from vitalis.ui.workspaces.discover import DiscoverWorkspace
from vitalis.ui.workspaces.explore import ExploreWorkspace
from vitalis.ui.workspaces.library import LibraryWorkspace
from vitalis.ui.workspaces.overview import OverviewWorkspace
from vitalis.ui.workspaces.simulate import SimulateWorkspace

NAVIGATION = ["Overview", "Explore", "Construct", "Simulate", "Discover", "Library"]


class MainWindow(QMainWindow):
    def __init__(self, state: AppState | None = None) -> None:
        super().__init__()
        self.state = state or AppState()
        self.setWindowTitle(f"VITALIS {__version__}")
        self.resize(1440, 900)

        self.nav = QListWidget()
        self.nav.addItems(NAVIGATION)
        self.nav.setFixedWidth(140)
        self.nav.setStyleSheet(
            "QListWidget { font-size: 14px; } QListWidget::item { padding: 8px; }"
        )
        self.stack = QStackedWidget()
        self.overview = OverviewWorkspace(self.state)
        self.explore = ExploreWorkspace(self.state)
        self.construct = ConstructWorkspace(self.state)
        self.simulate = SimulateWorkspace(self.state)
        self.discover = DiscoverWorkspace(self.state)
        self.library = LibraryWorkspace(self.state)
        self.workspaces = [
            self.overview,
            self.explore,
            self.construct,
            self.simulate,
            self.discover,
            self.library,
        ]
        for w in self.workspaces:
            self.stack.addWidget(w)
        self.nav.currentRowChanged.connect(self.stack.setCurrentIndex)
        self.nav.setCurrentRow(0)

        central = QWidget()
        lay = QHBoxLayout(central)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.nav)
        lay.addWidget(self.stack, 1)
        self.setCentralWidget(central)

        self.inspector = InspectorPanel(self.state)
        dock = QDockWidget("Inspector", self)
        dock.setWidget(self.inspector)
        dock.setFeatures(QDockWidget.DockWidgetFeature.DockWidgetMovable)
        dock.setMinimumWidth(360)
        self.addDockWidget(Qt.DockWidgetArea.RightDockWidgetArea, dock)

        self._menus()
        self.state.status_message.connect(lambda m: self.statusBar().showMessage(m, 8000))
        self.state.project_changed.connect(self._title)
        self.statusBar().showMessage("Ready")

    def _menus(self) -> None:
        file_menu = self.menuBar().addMenu("&File")
        for text, shortcut, slot in (
            ("&New project…", QKeySequence.StandardKey.New, self.new_project),
            ("&Open project…", QKeySequence.StandardKey.Open, self.open_project_dialog),
            ("&Close project", None, self.state.close_project),
            ("&Quit", QKeySequence.StandardKey.Quit, self.close),
        ):
            action = QAction(text, self)
            if shortcut is not None:
                action.setShortcut(shortcut)
            action.triggered.connect(slot)
            file_menu.addAction(action)
        go = self.menuBar().addMenu("&Go")
        for i, name in enumerate(NAVIGATION):
            action = QAction(name, self)
            action.setShortcut(f"Ctrl+{i + 1}")
            action.triggered.connect(lambda _=False, i=i: self.nav.setCurrentRow(i))
            go.addAction(action)

    def _title(self) -> None:
        name = self.state.project.name if self.state.project else "no project"
        self.setWindowTitle(f"VITALIS {__version__} — {name}")

    def go(self, name: str) -> None:
        self.nav.setCurrentRow(NAVIGATION.index(name))

    def new_project(self) -> None:
        directory = QFileDialog.getExistingDirectory(self, "Choose an empty folder for the project")
        if not directory:
            return
        name, ok = QInputDialog.getText(
            self, "New project", "Project name", text=Path(directory).name
        )
        if ok and name:
            try:
                self.state.create_project(directory, name)
            except Exception as exc:
                QMessageBox.warning(self, "Cannot create project", str(exc))

    def open_project_dialog(self) -> None:
        directory = QFileDialog.getExistingDirectory(self, "Open a VITALIS project folder")
        if directory:
            self.open_project(directory)

    def open_project(self, path: Path | str) -> None:
        try:
            self.state.open_project(path)
        except Exception as exc:
            QMessageBox.warning(self, "Cannot open project", str(exc))

    def closeEvent(self, event: QCloseEvent) -> None:
        self.simulate.shutdown()
        self.discover.shutdown()
        self.state.close_project()
        super().closeEvent(event)
