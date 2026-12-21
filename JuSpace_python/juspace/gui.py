"""Qt desktop recreation of the JuSpace 2.1 three-tab application."""
import json
import logging
from pathlib import Path
import sys
import threading
import traceback
from PySide6 import QtCore, QtGui, QtWidgets as W
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.figure import Figure
from .core import DESIGNS, DESCRIPTIONS, METRICS, CancelledError
from .analysis import (DATA_ROOT, PROJECT_ROOT, run_analysis, result_table, load_analysis,
                       save_settings, save_result)
from .imaging import expand_volumes
from .plotting import bar_plot, scatter_plot

IMAGE_FILTER = 'Brain images (*.nii *.nii.gz *.img);;All files (*)'
ROLE = QtCore.Qt.ItemDataRole.UserRole


class Worker(QtCore.QObject):
    progress = QtCore.Signal(str)
    completed = QtCore.Signal(object)
    failed = QtCore.Signal(str)
    finished = QtCore.Signal()

    def __init__(self, settings):
        super().__init__()
        self.settings = settings
        self.cancel = threading.Event()

    @QtCore.Slot()
    def run(self):
        try:
            self.completed.emit(run_analysis(self.settings, self.progress.emit, self.cancel.is_set))
        except CancelledError:
            self.failed.emit('Analysis cancelled.')
        except Exception as error:
            logging.error('Analysis failed\n%s', traceback.format_exc())
            self.failed.emit(str(error))
        finally:
            self.finished.emit()


def button(text, callback, color=None):
    widget = W.QPushButton(text)
    widget.clicked.connect(callback)
    if color:
        widget.setStyleSheet(f'QPushButton {{background: {color}; color: white; padding: 5px 10px; border: 0; border-radius: 2px;}} QPushButton:disabled {{background: #c8cbd0;}}')
    return widget


def label(text, bold=False):
    widget = W.QLabel(text)
    if bold:
        font = widget.font()
        font.setBold(True)
        widget.setFont(font)
    return widget


def listbox(multi=False):
    widget = W.QListWidget()
    if multi:
        widget.setSelectionMode(W.QAbstractItemView.SelectionMode.ExtendedSelection)
    return widget


def paths(widget):
    return [widget.item(i).data(ROLE) for i in range(widget.count())]


def populate(widget, items, names=False):
    widget.clear()
    for path in items:
        item = W.QListWidgetItem(Path(path).name if names else str(path))
        item.setData(ROLE, str(path))
        item.setToolTip(str(path))
        widget.addItem(item)


def catalogue(folder):
    # WindowsPath ordering folds case; MATLAB/SPM sort filenames by character.
    return sorted(folder.glob('*.nii*'), key=lambda path: path.name)


def selected_paths(widget):
    return [widget.item(i).data(ROLE) for i in range(widget.count()) if widget.item(i).isSelected()]


class MainWindow(W.QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle('JuSpace 2.1 — Python')
        self.resize(900, 600)
        self.setMinimumSize(900, 600)
        self.result = None
        self.thread = None
        self.worker = None
        self.seed = 0
        self._loaded_template_order = None
        self.t1_path = str(DATA_ROOT/'mask'/'TPM.nii')+',1'
        self.setStyleSheet('''
            QMainWindow, QTabWidget::pane {background: #f5f5fa;}
            QListWidget, QTableWidget, QLineEdit, QComboBox, QSpinBox {background: white;}
            QTabBar::tab {padding: 8px 18px;}
            QComboBox {color: #202020;}
            QComboBox QAbstractItemView {
                background-color: white;
                color: #202020;
                selection-background-color: #287db1;
                selection-color: white;
            }
            QComboBox QAbstractItemView::item:hover,
            QComboBox QAbstractItemView::item:selected {
                background-color: #287db1;
                color: white;
            }
            QListWidget::item:selected:active,
            QListWidget::item:selected:!active {
                background-color: #287db1;
                color: white;
            }
            QListWidget::item:selected:disabled {
                background-color: #d7e4ed;
                color: #536575;
            }
        ''')
        icon = DATA_ROOT/'splash.ico'
        if icon.exists():
            self.setWindowIcon(QtGui.QIcon(str(icon)))
        menu = self.menuBar().addMenu('File')
        menu.addAction('Load Existing Analysis...', self.load_existing)
        menu.addAction('Save Analysis Settings...', self.save_configuration)
        menu.addAction('Save Results As...', self.save_results_as)
        menu.addSeparator()
        menu.addAction('Exit', self.close)
        advanced = self.menuBar().addMenu('Options')
        advanced.addAction('Random seed...', self.choose_seed)
        advanced.addAction('T1 probability image...', self.choose_t1)
        advanced.addAction('Add PET templates...', lambda: self.add_templates(self.pet_list))
        advanced.addAction('Add cellular markers...', lambda: self.add_templates(self.cell_list))
        help_menu = self.menuBar().addMenu('Help')
        help_menu.addAction('Template sources and citations', self.show_sources)
        help_menu.addAction('Compatibility notes', lambda: self.show_text(PROJECT_ROOT/'COMPATIBILITY.md', 'v2.1 compatibility'))
        help_menu.addAction('About', self.about)
        central = W.QWidget()
        self.setCentralWidget(central)
        outer = W.QVBoxLayout(central)
        self.tabs = W.QTabWidget()
        outer.addWidget(self.tabs, 1)
        self.build_inputs()
        self.build_metrics()
        self.build_results()
        navigation = W.QHBoxLayout()
        self.previous = button('Previous', lambda: self.tabs.setCurrentIndex(max(0, self.tabs.currentIndex()-1)))
        self.next = button('Next', lambda: self.tabs.setCurrentIndex(min(2, self.tabs.currentIndex()+1)))
        navigation.addWidget(self.previous)
        navigation.addStretch()
        logo = W.QLabel()
        if (DATA_ROOT/'splash.png').exists():
            logo.setPixmap(QtGui.QPixmap(str(DATA_ROOT/'splash.png')).scaled(58, 48, QtCore.Qt.AspectRatioMode.KeepAspectRatio, QtCore.Qt.TransformationMode.SmoothTransformation))
        navigation.addWidget(logo)
        navigation.addStretch()
        navigation.addWidget(self.next)
        outer.addLayout(navigation)
        self.tabs.currentChanged.connect(self.tab_changed)
        self.tabs.setTabEnabled(2, False)
        self.tab_changed(0)
        self.statusBar().showMessage('Ready • JuSpace v2.1 numerical compatibility')

    def build_inputs(self):
        tab = W.QWidget()
        self.tabs.addTab(tab, 'Inputs')
        grid = W.QGridLayout(tab)
        grid.setContentsMargins(20, 24, 20, 20)
        grid.setHorizontalSpacing(20)
        grid.setVerticalSpacing(12)
        grid.addWidget(label('Select Atlas:', True), 0, 0)
        self.atlas_combo = W.QComboBox()
        self.atlas_combo.setView(W.QListView())
        for atlas in catalogue(DATA_ROOT/'atlas'):
            self.atlas_combo.addItem(atlas.name, str(atlas))
        index = self.atlas_combo.findText('m_labels_Neuromorphometrics.nii')
        self.atlas_combo.setCurrentIndex(max(0, index))
        grid.addWidget(self.atlas_combo, 0, 1)
        grid.addWidget(button('Custom Atlas', self.custom_atlas, '#80b3e6'), 0, 2, 1, 2, alignment=QtCore.Qt.AlignmentFlag.AlignLeft)
        grid.addWidget(label('Study Design:', True), 1, 0)
        self.design = W.QComboBox()
        self.design.setView(W.QListView())
        self.design.addItems(DESIGNS)
        self.design.setMinimumWidth(255)
        self.design.setSizeAdjustPolicy(W.QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self.design.currentIndexChanged.connect(self.design_changed)
        grid.addWidget(self.design, 1, 1)
        self.description = label(DESCRIPTIONS[0])
        self.description.setWordWrap(True)
        self.description.setStyleSheet('color: #4c4c4c; font-style: italic;')
        grid.addWidget(self.description, 1, 2, 1, 2)
        grid.addWidget(button('Select Save Directory', self.choose_output, '#b8b878'), 2, 0, 1, 2)
        name_box = W.QWidget()
        name_layout = W.QVBoxLayout(name_box)
        name_layout.setContentsMargins(0, 0, 0, 0)
        name_layout.addWidget(label('Name save', True))
        self.name = W.QLineEdit()
        name_layout.addWidget(self.name)
        grid.addWidget(name_box, 2, 2, 1, 2)
        self.output_dir = label('')
        self.output_dir.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
        self.output_dir.setWordWrap(True)
        grid.addWidget(self.output_dir, 3, 0, 1, 4)
        self.first_list, self.second_list = listbox(True), listbox(True)
        first = self.image_group('First', self.first_list)
        self.second_group = self.image_group('Second', self.second_list)
        grid.addWidget(first, 4, 0, 1, 2)
        grid.addWidget(self.second_group, 4, 2, 1, 2)
        grid.setRowStretch(4, 1)
        grid.setColumnStretch(1, 1)
        grid.setColumnMinimumWidth(0, 100)
        grid.setColumnMinimumWidth(2, 100)
        grid.setColumnStretch(3, 1)
        self.design_changed(0)

    def image_group(self, title, widget):
        group = W.QWidget()
        layout = W.QVBoxLayout(group)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(button(f'Select {title} Set', lambda: self.choose_images(widget), '#80b3e6'), alignment=QtCore.Qt.AlignmentFlag.AlignLeft)
        layout.addWidget(label(f'{title} Set Images:', True))
        widget.setDragDropMode(W.QAbstractItemView.DragDropMode.InternalMove)
        widget.setDefaultDropAction(QtCore.Qt.DropAction.MoveAction)
        layout.addWidget(widget, 1)
        controls = W.QHBoxLayout()
        controls.addWidget(button('Add', lambda: self.choose_images(widget, append=True)))
        controls.addWidget(button('Remove', lambda: self.remove_images(widget)))
        controls.addWidget(button('Clear', widget.clear))
        layout.addLayout(controls)
        widget.setToolTip('Drag to reorder. Pair-wise designs match images by row order.')
        return group

    def build_metrics(self):
        tab = W.QWidget()
        self.tabs.addTab(tab, 'Templates and Metrics')
        grid = W.QGridLayout(tab)
        grid.setContentsMargins(20, 20, 20, 20)
        grid.setHorizontalSpacing(24)
        for column, title in enumerate(['PET/Neurotransmitter Templates:', 'Cellular Markers:', 'Select Analysis Type:']):
            grid.addWidget(label(title, True), 0, column)
        self.pet_list, self.cell_list, self.metric_list = listbox(True), listbox(True), listbox()
        populate(self.pet_list, catalogue(DATA_ROOT/'PETatlas'), names=True)
        populate(self.cell_list, catalogue(DATA_ROOT/'CELLatlas'), names=True)
        self.pet_list.itemSelectionChanged.connect(self.template_selection_changed)
        self.cell_list.itemSelectionChanged.connect(self.template_selection_changed)
        self.metric_list.addItems(METRICS)
        for i, widget in enumerate([self.pet_list, self.cell_list, self.metric_list]):
            grid.addWidget(widget, 1, i)
            grid.setColumnStretch(i, 1)
        perm = W.QWidget()
        layout = W.QVBoxLayout(perm)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(label('Number of permutations', True))
        self.permutations = W.QSpinBox()
        self.permutations.setRange(1, 1000000)
        self.permutations.setValue(1000)
        layout.addWidget(self.permutations)
        grid.addWidget(perm, 2, 0)
        self.t1 = W.QCheckBox('Partial volume effect correction\nusing T1 probabilities')
        grid.addWidget(self.t1, 2, 1)
        instructions = label('Please cite the reference for each image as\ndescribed in Sources_templates_release.md.\nTo (un)select multiple images keep CTRL pressed.')
        instructions.setWordWrap(True)
        instructions.setStyleSheet('font-size: 11px;')
        grid.addWidget(instructions, 2, 2)
        self.run_button = button('Run Analysis', self.start_analysis, '#3399cc')
        self.run_button.setMinimumHeight(40)
        grid.addWidget(self.run_button, 3, 0, 1, 3)
        grid.setRowStretch(1, 1)

    def build_results(self):
        tab = W.QWidget()
        self.tabs.addTab(tab, 'Results')
        outer = W.QVBoxLayout(tab)
        split = W.QSplitter()
        self.figure = Figure(figsize=(5, 5), dpi=100)
        self.canvas = FigureCanvasQTAgg(self.figure)
        split.addWidget(self.canvas)
        selectors = W.QWidget()
        selection_layout = W.QVBoxLayout(selectors)
        selection_layout.addWidget(label('Select plot items', True))
        self.x_list, self.y_list = listbox(True), listbox(True)
        selection_layout.addWidget(self.x_list)
        selection_layout.addWidget(self.y_list)
        self.plot_button = button('Plot selected', self.draw_plot)
        selection_layout.addWidget(self.plot_button)
        split.addWidget(selectors)
        table_panel = W.QWidget()
        table_layout = W.QVBoxLayout(table_panel)
        table_layout.addWidget(label('Results table', True))
        self.table = W.QTableWidget()
        self.table.setEditTriggers(W.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setAlternatingRowColors(True)
        self.table.setSelectionBehavior(W.QAbstractItemView.SelectionBehavior.SelectRows)
        table_layout.addWidget(self.table)
        split.addWidget(table_panel)
        split.setSizes([530, 150, 300])
        outer.addWidget(split, 1)
        controls = W.QHBoxLayout()
        self.plot_mode = W.QComboBox()
        self.plot_mode.addItems(['Bar plot', 'Scatter plot'])
        self.plot_mode.currentIndexChanged.connect(self.plot_changed)
        self.rank = W.QCheckBox('Rank Plot')
        self.rank.toggled.connect(self.draw_plot)
        self.fdr = W.QCheckBox('FDR sign.')
        self.fdr.toggled.connect(self.draw_plot)
        controls.addWidget(self.plot_mode)
        controls.addWidget(self.rank)
        controls.addWidget(self.fdr)
        controls.addWidget(button('Save figure', self.save_figure, '#3399cc'))
        controls.addStretch()
        outer.addLayout(controls)
        self.plot_changed(0)

    def tab_changed(self, index):
        self.previous.setEnabled(index > 0)
        self.next.setEnabled(index < 2 and (index == 0 or self.result is not None))

    def design_changed(self, index):
        self.description.setText(DESCRIPTIONS[index])
        self.second_group.setVisible(index in (0, 1, 2, 5, 6))

    def custom_atlas(self):
        path, _ = W.QFileDialog.getOpenFileName(self, 'Select Custom Atlas', '', IMAGE_FILTER)
        if path:
            self.atlas_combo.addItem(Path(path).name, path)
            self.atlas_combo.setCurrentIndex(self.atlas_combo.count()-1)

    def choose_images(self, widget, append=False):
        selected, _ = W.QFileDialog.getOpenFileNames(self, 'Select Images (paired sets must have matching order)', '', IMAGE_FILTER)
        if selected:
            try:
                new_paths = expand_volumes(selected)
                populate(widget, (paths(widget) if append else [])+new_paths)
            except Exception as error:
                self.error(str(error))

    def remove_images(self, widget):
        for item in widget.selectedItems():
            widget.takeItem(widget.row(item))

    def choose_output(self):
        folder = W.QFileDialog.getExistingDirectory(self, 'Select Save Directory', self.output_dir.text())
        if folder:
            self.output_dir.setText(folder)

    def choose_seed(self):
        seed, ok = W.QInputDialog.getInt(self, 'Random seed', 'Seed for reproducible Python permutations:', self.seed, 0, 2147483647)
        if ok:
            self.seed = seed

    def choose_t1(self):
        path, _ = W.QFileDialog.getOpenFileName(self, 'T1 probability image (first volume used)', '', IMAGE_FILTER)
        if path:
            self.t1_path = expand_volumes([path])[0]

    def add_templates(self, widget):
        selected, _ = W.QFileDialog.getOpenFileNames(self, 'Select Templates', '', IMAGE_FILTER)
        if selected:
            populate(widget, paths(widget)+selected, names=True)

    def template_selection_changed(self):
        self._loaded_template_order = None

    def settings(self):
        selected = selected_paths(self.pet_list)+selected_paths(self.cell_list)
        if self._loaded_template_order is not None and set(selected) == set(self._loaded_template_order):
            selected = list(self._loaded_template_order)
        return {'atlas': self.atlas_combo.currentData(), 'set1': paths(self.first_list),
                'set2': paths(self.second_list),
                'templates': selected,
                'output_dir': self.output_dir.text(), 'name': self.name.text(), 't1': self.t1_path,
                'view': {'scatter': self.plot_mode.currentIndex() == 1, 'rank': self.rank.isChecked(),
                         'fdr': self.fdr.isChecked(), 'x_indices': [self.x_list.row(i) for i in self.x_list.selectedItems()],
                         'y_indices': [self.y_list.row(i) for i in self.y_list.selectedItems()]},
                'analysis': {'design': self.design.currentIndex(), 'metric': self.metric_list.currentRow()+1,
                             'permutations': self.permutations.value(), 'adjust_t1': self.t1.isChecked(), 'seed': self.seed}}

    def start_analysis(self):
        if self.thread is not None:
            return
        settings = self.settings()
        if not settings['atlas'] or not settings['set1'] or not settings['templates']:
            self.error('Select an atlas, first-set images, and at least one PET template or cellular marker.')
            return
        from .core import Options
        try:
            Options(**settings['analysis'])
        except ValueError as error:
            self.error(str(error))
            return
        self.progress_dialog = W.QProgressDialog('Running analysis...', 'Cancel', 0, 0, self)
        self.progress_dialog.setWindowTitle('Please Wait')
        self.progress_dialog.setWindowModality(QtCore.Qt.WindowModality.WindowModal)
        self.progress_dialog.setMinimumDuration(0)
        self.progress_dialog.setAutoClose(False)
        self.worker = Worker(settings)
        self.thread = QtCore.QThread(self)
        self.worker.moveToThread(self.thread)
        self.thread.started.connect(self.worker.run)
        self.worker.progress.connect(self.progress_dialog.setLabelText)
        self.worker.progress.connect(self.statusBar().showMessage)
        self.worker.completed.connect(self.analysis_complete)
        self.worker.failed.connect(self.analysis_failed)
        self.worker.finished.connect(self.thread.quit)
        self.worker.finished.connect(self.worker.deleteLater)
        self.thread.finished.connect(self.thread.deleteLater)
        self.thread.finished.connect(self.worker_finished)
        self.progress_dialog.canceled.connect(self.cancel_analysis)
        self.run_button.setEnabled(False)
        self.thread.start()
        self.progress_dialog.show()

    def cancel_analysis(self):
        if self.worker:
            self.worker.cancel.set()
        self.statusBar().showMessage('Cancelling analysis...')

    @QtCore.Slot()
    def worker_finished(self):
        self.thread = None
        self.worker = None
        self.run_button.setEnabled(True)

    @QtCore.Slot(str)
    def analysis_failed(self, text):
        self.progress_dialog.close()
        self.statusBar().showMessage(text)
        if text != 'Analysis cancelled.':
            self.error(text)

    @QtCore.Slot(object)
    def analysis_complete(self, result):
        self.progress_dialog.close()
        self.show_result(result)
        self.statusBar().showMessage(f"Saved: {result['saved_path']}")

    def show_result(self, result):
        self.result = result
        columns, rows = result_table(result)
        self.table.setColumnCount(len(columns))
        self.table.setRowCount(len(rows))
        self.table.setHorizontalHeaderLabels(columns)
        for i, row in enumerate(rows):
            for j, value in enumerate(row):
                text = f'{value:.6g}' if isinstance(value, (float, int)) else str(value)
                item = W.QTableWidgetItem(text)
                item.setToolTip(str(value))
                self.table.setItem(i, j, item)
        self.table.resizeColumnsToContents()
        populate(self.x_list, result['filesPET'], names=True)
        y_names = result['set1_images'] if len(result['data']) > 1 else ['data modality']
        populate(self.y_list, y_names, names=True)
        if self.x_list.count():
            self.x_list.item(0).setSelected(True)
        if self.y_list.count():
            self.y_list.item(0).setSelected(True)
        self.plot_mode.setCurrentIndex(0)
        self.fdr.setChecked(True)
        self.tabs.setTabEnabled(2, True)
        self.tabs.setCurrentIndex(2)
        self.draw_plot()

    def plot_changed(self, index):
        scatter = index == 1
        for widget in [self.x_list, self.y_list, self.plot_button, self.rank]:
            widget.setEnabled(scatter)
        self.fdr.setEnabled(not scatter)
        self.draw_plot()

    def draw_plot(self, *_):
        if self.result is None:
            return
        try:
            if self.plot_mode.currentIndex() == 0:
                bar_plot(self.figure, self.result, self.fdr.isChecked())
            else:
                x = sorted(self.x_list.row(item) for item in self.x_list.selectedItems())
                y = sorted(self.y_list.row(item) for item in self.y_list.selectedItems())
                scatter_plot(self.figure, self.result, x, y, self.rank.isChecked())
            self.canvas.draw_idle()
        except Exception as error:
            logging.exception('Plot failed')
            self.error(str(error))

    def save_figure(self):
        if self.result is None:
            return
        path, _ = W.QFileDialog.getSaveFileName(self, 'Save figure', 'JuSpace.png', 'PNG (*.png);;PDF (*.pdf);;SVG (*.svg);;TIFF (*.tiff);;JPEG (*.jpg)')
        if path:
            try:
                self.figure.savefig(path, dpi=300, bbox_inches='tight')
                self.statusBar().showMessage(f'Figure saved: {path}')
            except Exception as error:
                self.error(str(error))

    def save_configuration(self):
        path, _ = W.QFileDialog.getSaveFileName(self, 'Save Analysis Settings', 'JuSpace-settings.json', 'JuSpace settings (*.json)')
        if path:
            try:
                save_settings(self.settings(), path)
                self.statusBar().showMessage(f'Settings saved: {path}')
            except Exception as error:
                self.error(str(error))

    def save_results_as(self):
        if self.result is None:
            self.error('Run or load an analysis first.')
            return
        path, _ = W.QFileDialog.getSaveFileName(self, 'Save Results', 'JuSpace.mat', 'MATLAB results (*.mat)')
        if path:
            try:
                result = dict(self.result)
                result['settings'] = dict(self.result.get('settings', {}))
                result['settings']['view'] = self.settings()['view']
                save_result(result, path)
            except Exception as error:
                self.error(str(error))

    def load_existing(self):
        path, _ = W.QFileDialog.getOpenFileName(self, 'Load Existing Analysis', '', 'JuSpace analysis (*.mat *.json)')
        if path:
            try:
                settings, result = load_analysis(path)
                self.apply_settings(settings)
                if result is not None:
                    self.show_result(result)
                    self.apply_view(settings.get('view', {}))
                else:
                    self.result = None
                    self.tabs.setTabEnabled(2, False)
                    self.tabs.setCurrentIndex(0)
                self.statusBar().showMessage(f'Loaded: {path}')
            except Exception as error:
                self.error(str(error))

    def apply_settings(self, settings):
        # An imported analysis is authoritative about column order, including
        # deliberately non-alphabetical selections. Manual edits return to
        # catalogue order for newly selected templates.
        pet_blocker = QtCore.QSignalBlocker(self.pet_list)
        cell_blocker = QtCore.QSignalBlocker(self.cell_list)
        resolved_order = []
        atlas = settings.get('atlas')
        if atlas:
            if not Path(atlas).exists() and (DATA_ROOT/'atlas'/Path(atlas).name).exists():
                atlas = str(DATA_ROOT/'atlas'/Path(atlas).name)
            index = self.atlas_combo.findData(atlas)
            if index < 0:
                self.atlas_combo.addItem(Path(atlas).name, atlas)
                index = self.atlas_combo.count()-1
            self.atlas_combo.setCurrentIndex(index)
        populate(self.first_list, settings.get('set1', []))
        populate(self.second_list, settings.get('set2', []))
        self.pet_list.clearSelection()
        self.cell_list.clearSelection()
        for path in settings.get('templates', []):
            found = False
            original_exists = Path(path).exists()
            for widget in [self.pet_list, self.cell_list]:
                for i in range(widget.count()):
                    if widget.item(i).data(ROLE) == path or (not original_exists and Path(widget.item(i).data(ROLE)).name == Path(path).name):
                        widget.item(i).setSelected(True)
                        resolved_order.append(widget.item(i).data(ROLE))
                        found = True
            if not found:
                item = W.QListWidgetItem(Path(path).name)
                item.setData(ROLE, path)
                self.pet_list.addItem(item)
                item.setSelected(True)
                resolved_order.append(path)
        self.name.setText(settings.get('name', ''))
        self.output_dir.setText(settings.get('output_dir', ''))
        options = settings.get('analysis', {})
        self.design.setCurrentIndex(options.get('design', 0))
        self.metric_list.setCurrentRow(options.get('metric', 0)-1)
        self.permutations.setValue(options.get('permutations', 1000))
        self.t1.setChecked(options.get('adjust_t1', False))
        self.seed = options.get('seed', 0)
        self.t1_path = settings.get('t1', self.t1_path)
        self._loaded_template_order = resolved_order
        pet_blocker.unblock()
        cell_blocker.unblock()

    def apply_view(self, view):
        if not view:
            return
        for key, widget in [('x_indices', self.x_list), ('y_indices', self.y_list)]:
            if key in view:
                widget.clearSelection()
                for index in view[key]:
                    if 0 <= index < widget.count():
                        widget.item(index).setSelected(True)
        self.rank.setChecked(view.get('rank', False))
        self.fdr.setChecked(view.get('fdr', False))
        self.plot_mode.setCurrentIndex(int(view.get('scatter', False)))
        self.draw_plot()

    def show_sources(self):
        self.show_text(DATA_ROOT/'Sources_templates_release.md', 'Template sources and citations')

    def show_text(self, path, title):
        dialog = W.QDialog(self)
        dialog.setWindowTitle(title)
        dialog.resize(780, 620)
        layout = W.QVBoxLayout(dialog)
        text = W.QTextBrowser()
        text.setOpenExternalLinks(True)
        text.setMarkdown(path.read_text(encoding='utf-8') if path.exists() else f'File not found: {path}')
        layout.addWidget(text)
        layout.addWidget(button('Close', dialog.accept))
        dialog.exec()

    def about(self):
        W.QMessageBox.about(self, 'JuSpace 2.1 — Python',
            'Python port of JuSpace v2.1 by Juergen Dukart and colleagues.\n\n'
            'Dukart et al. (2021), Human Brain Mapping 42:555–566.\nDOI: 10.1002/hbm.25244\n\n'
            'Upstream: https://github.com/juryxy/JuSpace\n'
            'CC BY-NC-SA 4.0; individual templates have their own source terms.\n\n'
            'Numerical conventions follow v2.1. See Help → Compatibility notes.')

    def error(self, text):
        W.QMessageBox.warning(self, 'JuSpace', text)

    def closeEvent(self, event):
        if self.thread is not None:
            self.cancel_analysis()
            event.ignore()
            self.statusBar().showMessage('Cancelling analysis; close the window again when it has stopped.')
        else:
            event.accept()


def main():
    logging.basicConfig(filename=PROJECT_ROOT/'error_log.txt', level=logging.ERROR,
                        format='%(asctime)s %(levelname)s %(message)s', encoding='utf-8')
    app = W.QApplication.instance() or W.QApplication(sys.argv)
    app.setApplicationName('JuSpace Python')
    app.setOrganizationName('JuSpace')
    app.setStyle('Fusion')
    app.setFont(QtGui.QFont('Segoe UI', 9))
    if not any((DATA_ROOT/'atlas').glob('*.nii*')):
        W.QMessageBox.critical(None, 'JuSpace assets missing',
            'The atlas/template bundle has not been installed.\n\n'
            'Run the setup script in the JuSpace Python folder, or run\n'
            'python scripts/download_assets.py using its virtual environment.\n\n'
            f'Expected data folder: {DATA_ROOT}')
        sys.exit(1)
    window = MainWindow()
    window.show()
    sys.exit(app.exec())
