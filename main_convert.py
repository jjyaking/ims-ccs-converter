# -*- coding: utf-8 -*-
# Author: jjyaking
"""IMS-MS extraction and CCS calibration application."""
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle
from PyQt6.QtCore import Qt, QThread, pyqtSignal, QTimer, QSignalBlocker
from PyQt6.QtWidgets import (QApplication, QMainWindow, QFileDialog, QDialog,
                             QTableWidgetItem, QMessageBox, QProgressDialog)

if __package__:
    from .convert_gui import Ui_Form, Ui_InstrumentDialog
    from .Ui_child_fig import Ui_child1
    from .calibration_ccs_function import (
        IMSData, IMSCalibration, CALIBRATION_COLUMNS, default_instrument,
        read_calibration, validate_calibration, td_to_tc, ccs_n2_he)
else:
    from convert_gui import Ui_Form, Ui_InstrumentDialog
    from Ui_child_fig import Ui_child1
    from calibration_ccs_function import (
        IMSData, IMSCalibration, CALIBRATION_COLUMNS, default_instrument,
        read_calibration, validate_calibration, td_to_tc, ccs_n2_he)


class IMSLoader(QThread):
    progress = pyqtSignal(str)
    loaded = pyqtSignal(object)
    failed = pyqtSignal(str)

    def __init__(self, filename, mass_range, parent=None):
        super().__init__(parent)
        self.filename = filename
        self.mass_range = mass_range

    def run(self):
        try:
            data = IMSData(self.filename)
            source = 'RAW' if Path(self.filename).suffix.lower() == '.raw' else 'mzML'
            data.read(progress_callback=lambda count: self.progress.emit(
                f'Reading {source}… {count:,} spectra scanned'))
            self.progress.emit('Checking the file’s m/z range…')
            mass_range = data.file_mass_range(step=self.mass_range[2])
            self.progress.emit('Extracting drift-time and mass spectra…' if data.has_ims
                               else 'No IMS data found; extracting mass spectrum…')
            data.process(mass_range)
            self.loaded.emit(data)
        except Exception as error:
            self.failed.emit(str(error))


class MyMainForm(QMainWindow, Ui_Form):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setupUi(self)
        self.setWindowTitle('IMS / CCS Converter')
        self.filepath = str(Path.cwd())
        self.fname = ''
        self.instrument = default_instrument()
        self.ims_data = None
        self.calibration = None
        self.ccs_np = np.empty((0, 2))
        self.mass_np = np.empty((0, 2))
        self.dt_np = np.empty((0, 2))
        self.ccs_dialog = None
        self.loader = None
        self._updating_plots = False
        self._dt_range = None
        self._dt_preview = None
        self._before_dt = None
        self._mass_view_dragging = False
        self._mass_view_timer = QTimer(self)
        self._mass_view_timer.setSingleShot(True)
        self._mass_view_timer.setInterval(250)
        self._mass_view_timer.timeout.connect(self.apply_mass_view_range)
        self.widget_2figs.set_auto_scale_y(True)
        self.setup_connections()
        self.clear_ccs_plot('Load calibration and IMS data to plot CCS.')
        self.statusBar().showMessage('Set instrument parameters to match the acquisition.')

    def setup_connections(self):
        self.load_raw_action.triggered.connect(self.load_raw)
        self.load_mzml_action.triggered.connect(self.load_tofms)
        self.load_calib_buttom.clicked.connect(self.load_calibration)
        self.save_calibration_button.clicked.connect(self.save_mass_list)
        self.toggle_use_button.clicked.connect(self.toggle_calibration_use)
        self.ass_add_table_buttom.clicked.connect(self.add_one_row)
        self.remove_row_button.clicked.connect(self.remove_selected_rows)
        self.ass_fit_buttom.clicked.connect(self.fit_new_mass)
        self.update_buttom.clicked.connect(self.update_tof_plot)
        self.save_ms_button.clicked.connect(self.save_mass_spectrum)
        self.save_ccs_button.clicked.connect(self.save_mass)
        self.popout_button.clicked.connect(self.fig_pop_plot)
        self.auto_popout_checkbox.toggled.connect(self.auto_popout_changed)
        self.instrument_button.clicked.connect(self.edit_instrument)
        self.method_combo.currentIndexChanged.connect(self.calibration_method_changed)
        self.ccs_gas_combo.currentIndexChanged.connect(self.calibration_method_changed)
        self.mass_list_tableWidget.itemChanged.connect(self.invalidate_calibration)
        for widget in (self.mass_min_input, self.mass_max_input):
            widget.valueChanged.connect(self.mass_range_changed)
        for widget in (self.target_mz_input, self.mass_step_input, self.charge_input):
            widget.valueChanged.connect(self.update_tof_plot)
        self.charge_input.lineEdit().textEdited.connect(self.charge_text_edited)
        canvas = self.widget_2figs.canvas1
        canvas.ax_ms.callbacks.connect('xlim_changed', self.mass_view_changed)
        canvas.mpl_connect('button_press_event', self.spectrum_press)
        canvas.mpl_connect('button_release_event', self.spectrum_release)
        canvas.mpl_connect('motion_notify_event', self.dt_view_motion)
        nav = self.widget_2figs.nav
        nav.addSeparator()
        self.reset_dt_action = nav.addAction('Reset DT')
        self.reset_dt_action.setToolTip('Clear the drift-time selection and restore the previous m/z window')
        self.reset_dt_action.setEnabled(False)
        self.reset_dt_action.triggered.connect(self.reset_dt_selection)

    def spectrum_press(self, event):
        canvas = self.widget_2figs.canvas1
        if self.widget_2figs.nav.mode:
            self._mass_view_dragging = event.inaxes is canvas.ax_ms
        elif (event.button == 1 and event.inaxes is canvas.ax and self.dt_np.size
              and self.loader is None and not self._updating_plots):
            self._dt_preview = Rectangle((event.xdata, 0), 0, 1, transform=canvas.ax.get_xaxis_transform(),
                                         color='tab:orange', alpha=0.25)
            canvas.ax.add_artist(self._dt_preview)

    def dt_view_motion(self, event):
        canvas = self.widget_2figs.canvas1
        if self._dt_preview is not None and event.inaxes is canvas.ax:
            self._dt_preview.set_width(event.xdata - self._dt_preview.get_x())
            canvas.draw_idle()

    def spectrum_release(self, event):
        if self._mass_view_dragging:
            self._mass_view_dragging = False
            self.mass_view_changed(self.widget_2figs.canvas1.ax_ms)
        if self._dt_preview is not None:
            canvas = self.widget_2figs.canvas1
            start = self._dt_preview.get_x()
            self._dt_preview.remove()
            self._dt_preview = None
            canvas.draw_idle()
            if event.inaxes is canvas.ax and event.button == 1 and not self.widget_2figs.nav.mode:
                # Treat a few pixels of mouse movement as a single click.
                x_press = canvas.ax.transData.transform((start, 0))[0]
                self.select_dt(start, start if abs(event.x - x_press) < 3 else event.xdata)

    def select_dt(self, start, stop):
        """Select a single bin on click or the bins inside a dragged interval."""
        if not self.dt_np.size or self.loader is not None or self._updating_plots:
            return
        times = self.dt_np[:, 0]
        low, high = sorted((start, stop))
        selected = times[(times >= low) & (times <= high)]
        if start == stop:
            nearest = times[np.argmin(np.abs(times - start))]
            dt_range = (nearest, nearest)
        elif selected.size:
            dt_range = (selected[0], selected[-1])
        else:
            self.statusBar().showMessage('No time bins in the selection. Click to select the nearest bin.')
            return
        try:
            window = self.ims_data.mass_window_for_dt(dt_range, self.mass_step_input.value())
        except (ValueError, RuntimeError) as error:
            self.statusBar().showMessage(str(error))
            return
        if self._dt_range is None:
            self._before_dt = (self.mass_min_input.value(), self.mass_max_input.value(),
                               self.target_mz_input.value())
        self._dt_range = dt_range
        self.reset_dt_action.setEnabled(True)
        self.set_mass_window(*window)
        self.update_tof_plot()

    def reset_dt_selection(self):
        if self._dt_range is None:
            return
        self.set_mass_window(*self._before_dt)
        self._dt_range = self._before_dt = None
        self.reset_dt_action.setEnabled(False)
        self.update_tof_plot()

    def mass_view_changed(self, axes):
        if self._updating_plots or self.ims_data is None or self.loader is not None:
            return
        self._mass_view_timer.start()

    def apply_mass_view_range(self):
        """Apply a completed mass-axis zoom/pan once, without signal recursion."""
        if (self._updating_plots or self._mass_view_dragging
                or self.ims_data is None or self.loader is not None):
            return
        limits = self.widget_2figs.canvas1.ax_ms.get_xlim()
        if not np.all(np.isfinite(limits)):
            return
        low, high = sorted(limits)
        low = round(max(self.mass_min_input.minimum(), low), self.mass_min_input.decimals())
        high = round(min(self.mass_max_input.maximum(), high), self.mass_max_input.decimals())
        if low >= high or (low == self.mass_min_input.value() and high == self.mass_max_input.value()):
            return
        self.set_mass_window(low, high, (low + high) / 2)
        self.update_tof_plot()

    def set_mass_window(self, low, high, target):
        with QSignalBlocker(self.mass_min_input), QSignalBlocker(self.mass_max_input), QSignalBlocker(self.target_mz_input):
            self.mass_min_input.setValue(low)
            self.mass_max_input.setValue(high)
            self.target_mz_input.setValue(target)

    def mass_range_changed(self, *_):
        low, high = self.mass_min_input.value(), self.mass_max_input.value()
        if low < high:
            self.target_mz_input.blockSignals(True)
            try:
                self.target_mz_input.setValue((low + high) / 2)
            finally:
                self.target_mz_input.blockSignals(False)
        self.update_tof_plot()

    def charge_text_edited(self, text):
        # Clearing a spin box normally restores its last number on focus loss.
        # Reset to the unset sentinel instead, so an old charge cannot be reused.
        if not text.strip():
            self.charge_input.setValue(0)

    def report_error(self, error):
        self.statusBar().showMessage(str(error))
        QMessageBox.warning(self, 'IMS / CCS Converter', str(error))

    def choose_file(self, title, filters):
        filename, _ = QFileDialog.getOpenFileName(self, title, self.filepath, filters)
        if filename:
            self.filepath = str(Path(filename).parent)
        return filename

    def load_calibration(self):
        filename = self.choose_file('Load CCS calibration',
                                    'Calibration tables (*.csv *.tsv *.txt *.dat);;All files (*)')
        if not filename:
            return
        try:
            frame = read_calibration(filename)
            self.update_table(frame)
            self.calibration_file_input.setText(Path(filename).name)
            self.calibration_file_input.setCursorPosition(0)
            self.calibration_file_input.setToolTip(str(Path(filename).resolve()))
            self.fit_new_mass()
        except (ValueError, OSError, KeyError, pd.errors.ParserError) as error:
            self.report_error(error)

    def update_table(self, frame):
        enabled = frame.get('Use', pd.Series(True, index=frame.index))
        enabled = enabled.map(lambda value: str(value).strip().lower() not in ('false', '0', 'no'))
        frame = frame.drop(columns=['Use'], errors='ignore')
        table = self.mass_list_tableWidget
        table.blockSignals(True)
        try:
            table.setColumnCount(len(frame.columns) + 1)
            table.setHorizontalHeaderLabels(['Use', *frame.columns])
            table.setRowCount(len(frame))
            for row, values in enumerate(frame.itertuples(index=False, name=None)):
                table.setItem(row, 0, self.calibration_use_item(bool(enabled.iloc[row])))
                for column, value in enumerate(values, start=1):
                    item = QTableWidgetItem('' if pd.isna(value) else str(value))
                    item.setTextAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
                    table.setItem(row, column, item)
        finally:
            table.blockSignals(False)
        self.invalidate_calibration()

    @staticmethod
    def calibration_use_item(enabled=True):
        item = QTableWidgetItem()
        item.setFlags(Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable |
                      Qt.ItemFlag.ItemIsUserCheckable)
        item.setCheckState(Qt.CheckState.Checked if enabled else Qt.CheckState.Unchecked)
        item.setToolTip('Include this point in the calibration fit. Click Fit calibration after changing.')
        return item

    def calibration_frame(self, selected_only=True):
        table = self.mass_list_tableWidget
        columns = [table.horizontalHeaderItem(i).text() for i in range(1, table.columnCount())]
        enabled = [table.item(row, 0) is not None and
                   table.item(row, 0).checkState() == Qt.CheckState.Checked
                   for row in range(table.rowCount())]
        rows = [[table.item(row, column).text() if table.item(row, column) else ''
                 for column in range(1, table.columnCount())]
                for row in range(table.rowCount()) if not selected_only or enabled[row]]
        if selected_only and len(rows) < 2:
            raise ValueError('Select at least two calibration points in the Use column.')
        row_numbers = [row + 1 for row in range(table.rowCount())
                       if not selected_only or enabled[row]]
        frame = validate_calibration(pd.DataFrame(rows, columns=columns, index=row_numbers))
        if not selected_only:
            frame.insert(0, 'Use', enabled)
        return frame

    def invalidate_calibration(self, *_):
        self.toggle_use_button.setEnabled(self.mass_list_tableWidget.rowCount() > 0)
        self.toggle_use_button.setText('Deselect all' if self.all_calibrants_checked() else 'Select all')
        self.calibration = None
        self.clear_ccs_plot('Calibration changed. Click Fit calibration.')
        canvas = self.widget_figs_fit.canvas1
        message = ('Click Fit calibration to update the curve.'
                   if self.mass_list_tableWidget.rowCount()
                   else 'Load a calibration table to get started.')
        canvas.show_empty(canvas.ax, 'Calibration fit', message)

    def all_calibrants_checked(self):
        table = self.mass_list_tableWidget
        return table.rowCount() > 0 and all(
            table.item(row, 0).checkState() == Qt.CheckState.Checked
            for row in range(table.rowCount()))

    def toggle_calibration_use(self):
        table = self.mass_list_tableWidget
        state = Qt.CheckState.Unchecked if self.all_calibrants_checked() else Qt.CheckState.Checked
        with QSignalBlocker(table):
            for row in range(table.rowCount()):
                table.item(row, 0).setCheckState(state)
        self.invalidate_calibration()

    def add_one_row(self):
        table = self.mass_list_tableWidget
        with QSignalBlocker(table):
            row = table.rowCount()
            table.insertRow(row)
            table.setItem(row, 0, self.calibration_use_item())
        self.invalidate_calibration()

    def remove_selected_rows(self):
        table = self.mass_list_tableWidget
        rows = sorted({index.row() for index in table.selectedIndexes()}, reverse=True)
        if not rows:
            self.statusBar().showMessage('Select a calibration row or cell to remove.')
            return
        for row in rows:
            table.removeRow(row)
        self.invalidate_calibration()

    def fit_new_mass(self):
        self.invalidate_calibration()
        try:
            calibration = IMSCalibration(self.calibration_frame(), self.instrument,
                                         linear_gas=self.ccs_gas_combo.currentData())
            result = calibration.fit(self.method_combo.currentData())
            self.calibration = calibration
            self.plot_calibration()
            params = ', '.join(f'{value:.6g}' for value in result.x)
            self.statusBar().showMessage(f'{self.method_combo.currentText()} fitted: {params}')
            self.update_tof_plot()
        except (ValueError, RuntimeError, KeyError, FloatingPointError) as error:
            self.report_error(error)

    def calibration_method_changed(self, *_):
        if self.mass_list_tableWidget.rowCount():
            self.fit_new_mass()
        else:
            self.invalidate_calibration()

    def edit_instrument(self):
        dialog = QDialog(self)
        ui = Ui_InstrumentDialog()
        ui.setupUi(dialog, self.instrument)
        if dialog.exec() == QDialog.DialogCode.Accepted:
            self.instrument = SimpleNamespace(
                voltage_factor=ui.voltage_factor,
                **{key: widget.value() for key, widget in ui.inputs.items()})
            self.calibration_method_changed()

    def plot_calibration(self):
        cal = self.calibration
        frame = cal.cal_data
        result = cal.fit_results[cal.method]
        params = result.x
        observed, predicted = result.observed, result.predicted
        method_name = self.method_combo.currentText()
        ax = self.widget_figs_fit.canvas1.ax
        ax.clear()
        ax.set_axis_on()
        ax.set_navigate(True)
        if cal.method == 'linear':
            corrected = td_to_tc(frame['dt'].to_numpy(), frame['m/z'].to_numpy(), cal.inst)
            x = np.linspace(corrected.min(), corrected.max(), 200)
            slope, intercept = params
            ax.plot(corrected, observed, 'o', label='Calibrants')
            point_x, point_y = corrected, observed
            ax.plot(x, slope*x + intercept, '-', label='Linear fit')
            title = f'{method_name}   CCS = {slope:.4g} × dt′ {intercept:+.4g}'
            ax.set_xlabel('EDC-corrected drift time (ms)', fontsize=8)
            gas = 'He' if cal.ccs_gas == 'He' else 'N₂'
            ax.set_ylabel(f'CCS {gas} (Å²)', fontsize=8)
        else:
            if cal.method == 'power':
                title = f'{method_name}   a={params[0]:.5g}, b={params[1]:.5g}'
                label = 'CCS N₂ (Å²)'
            else:
                a, g, t0, d = result.blend_params
                scale = ''
                if cal.method == 'blend_free':
                    scale = 'a≈0, ' if 'a' in result.bound_parameters else f'a={a:.4g}, '
                title = (f'{method_name}   {scale}g={g:.4g}, '
                         f't₀={t0:.4g} ms, d={d:.4g}')
                label = 'Drift time (ms)'
            low, high = min(observed.min(), predicted.min()), max(observed.max(), predicted.max())
            ax.plot([low, high], [low, high], '--', color='gray')
            ax.plot(observed, predicted, 'o')
            point_x, point_y = observed, predicted
            ax.set_xlabel('Reference ' + label, fontsize=8)
            ax.set_ylabel('Fitted ' + label, fontsize=8)
        r2 = f'{result.r_squared:.5f}' if np.isfinite(result.r_squared) else 'N/A'
        title += f'\nR² = {r2}   RMSE = {result.rmse:.4g} {result.rmse_unit}   n = {len(frame)}'
        ax.set_title(title, fontsize=8)
        for row_number, x_value, y_value in zip(frame.index, point_x, point_y):
            ax.annotate(str(row_number), (x_value, y_value), xytext=(6, 6),
                        textcoords='offset points', fontsize=8,
                        ha='left', va='bottom',
                        bbox=dict(facecolor='white', edgecolor='none', alpha=0.7, pad=0.5))
        ax.margins(x=0.10, y=0.18)
        ax.tick_params(labelsize=8)
        self.widget_figs_fit.canvas1.fig.set_layout_engine('tight')
        self.widget_figs_fit.canvas1.draw_idle()

    def load_tofms(self):
        if self.loader is not None:
            return
        self.loadtof_buttom.setDefaultAction(self.load_mzml_action)
        filename = self.choose_file('Load IMS-MS data', 'mzML files (*.mzML *.mzml);;All files (*)')
        if not filename:
            return
        self.start_ims_loading(filename)

    def load_raw(self):
        if self.loader is not None:
            return
        self.loadtof_buttom.setDefaultAction(self.load_raw_action)
        filename = QFileDialog.getExistingDirectory(
            self, 'Select a Waters .raw acquisition folder', self.filepath)
        if not filename:
            return
        if Path(filename).suffix.lower() != '.raw':
            self.report_error('Select the .raw acquisition folder itself, not its parent folder.')
            return
        self.filepath = str(Path(filename).parent)
        self.start_ims_loading(filename)

    def start_ims_loading(self, filename):
        if self.loader is not None:
            return
        mass_range = (self.mass_min_input.value(), self.mass_max_input.value(),
                      self.mass_step_input.value())
        self.loading_dialog = QProgressDialog('Opening IMS data…', '', 0, 0, self)
        self.loading_dialog.setWindowTitle('Loading IMS-MS data')
        self.loading_dialog.setCancelButton(None)
        self.loading_dialog.setWindowModality(Qt.WindowModality.WindowModal)
        self.loading_dialog.setMinimumDuration(0)
        self.centralWidget().setEnabled(False)
        self.loader = IMSLoader(filename, mass_range, self)
        self.loader.progress.connect(self.loading_dialog.setLabelText)
        self.loader.loaded.connect(self.ims_loaded)
        self.loader.failed.connect(self.ims_failed)
        self.loader.finished.connect(self.ims_loading_finished)
        self.loading_dialog.show()
        self.loader.start()

    def ims_loaded(self, data):
        self.loading_dialog.setLabelText('Updating plots…')
        low, high, _ = data.mz_range
        self.set_mass_window(low, high, (low + high) / 2)
        self._dt_range = self._before_dt = None
        self.reset_dt_action.setEnabled(False)
        self.reset_dt_action.setVisible(data.has_ims)
        self.widget_2figs.nav.update()
        self.ims_data = data
        for widget in (self.target_mz_input, self.charge_input, self.auto_popout_checkbox):
            widget.setEnabled(data.has_ims)
        self.widget_2figs.nav.setEnabled(True)
        self.widget_2figs.nav.show()
        self.fname = data.filename
        self.toffile_name.setText(self.fname)
        self.toffile_name.setToolTip(self.fname)
        self.toffile_name.setCursorPosition(len(self.fname))
        self.update_tof_plot(processed=True)

    def ims_failed(self, message):
        self.loading_dialog.close()
        self.report_error(message)

    def ims_loading_finished(self):
        self.loading_dialog.close()
        self.loading_dialog.deleteLater()
        self.centralWidget().setEnabled(True)
        self.loader.deleteLater()
        self.loader = None

    def closeEvent(self, event):
        if self.loader is not None:
            self.statusBar().showMessage('Please wait for IMS data loading to finish before closing.')
            event.ignore()
            return
        super().closeEvent(event)

    def update_tof_plot(self, *_, processed=False):
        self._mass_view_timer.stop()
        self.clear_ccs_plot('Load and fit calibration to plot CCS.')
        if self.ims_data is None:
            return
        canvas = self.widget_2figs.canvas1
        self._updating_plots = True
        self._dt_preview = None
        canvas.ax.clear()
        canvas.ax_ms.clear()
        canvas.ax.set_axis_on()
        canvas.ax_ms.set_axis_on()
        canvas.ax.set_navigate(True)
        canvas.ax_ms.set_navigate(True)
        self.mass_np = np.empty((0, 2))
        self.dt_np = np.empty((0, 2))
        try:
            low, high = self.mass_min_input.value(), self.mass_max_input.value()
            if not processed:
                self.ims_data.process((low, high, self.mass_step_input.value()), dt_range=self._dt_range)
            if self.ims_data.has_ims:
                ims = self.ims_data.processed_data['ims']
                self.dt_np = ims[['dt', 'intensity']].to_numpy()
                canvas.ax.plot(self.dt_np[:, 0], self.dt_np[:, 1])
                canvas.ax.set_title(f'Drift-time distribution · m/z {low:g}–{high:g}')
                if self._dt_range is not None:
                    start, stop = self._dt_range
                    if start == stop:
                        canvas.ax.axvspan(start, stop, color='tab:orange', linewidth=2)
                        label = f'{start:.4f}'
                    else:
                        canvas.ax.axvspan(start, stop, color='tab:orange', alpha=0.25)
                        label = f'{start:.4f}–{stop:.4f}'
                    canvas.ax_ms.set_title(f'Mass spectrum · DT {label} ms')
            else:
                canvas.show_empty(canvas.ax, 'MS-only data',
                                  'No ion-mobility data found. The mass spectrum is shown below.')
            ms = self.ims_data.processed_data['ms']
            self.mass_np = ms[['mz', 'intensity']].to_numpy()
            canvas.ax_ms.plot(self.mass_np[:, 0], self.mass_np[:, 1])
            canvas.ax_ms.set_xlim(low, high)
            if not self.ims_data.has_ims:
                self.clear_ccs_plot('MS-only data loaded. Drift time and CCS conversion are unavailable.')
                return
            charge = self.charge_input.value()
            if charge <= 0:
                self.clear_ccs_plot('Set Charge z to a positive integer to convert drift time to CCS.')
                return
            if self.calibration is not None:
                mz = self.target_mz_input.value()
                if not low <= mz <= high:
                    raise ValueError('Ion m/z must lie inside the selected mass range.')
                converter = self.calibration.converter((mz, charge))
                if self.calibration.ccs_gas == 'N2' and self.ccs_gas_combo.currentData() == 'He':
                    self.ims_data.ccs_converter = lambda td: ccs_n2_he(converter(td))
                else:
                    self.ims_data.ccs_converter = converter
                self.ims_data.convert_ims()
                self.ccs_np = self.ims_data.converted_ims
                self.save_ccs_button.setEnabled(bool(self.ccs_np.size))
                self.popout_button.setEnabled(bool(self.ccs_np.size))
                self.statusBar().showMessage(
                    f'{self.method_combo.currentText()} · m/z {low:g}–{high:g} · '
                    f'{self.ims_data.excluded_points} drift-time points outside the valid CCS domain')
                self.update_popup()
                if self.auto_popout_checkbox.isChecked() and (self.ccs_dialog is None or not self.ccs_dialog.isVisible()):
                    self.fig_pop_plot()
        except (ValueError, RuntimeError, KeyError, FloatingPointError) as error:
            self.clear_ccs_plot(str(error))
            self.statusBar().showMessage(str(error))
        finally:
            self.save_ms_button.setEnabled(bool(self.mass_np.size))
            if self.ims_data.has_ims:
                canvas.ax.set_xlabel('Drift time (ms) · Click or drag to select')
            canvas.ax.set_ylabel('Intensity (a.u.)')
            canvas.ax_ms.set_xlabel('m/z')
            canvas.ax_ms.set_ylabel('Intensity (a.u.)')
            # Axes.clear() replaces its callback registry; reconnect each redraw.
            canvas.ax_ms.callbacks.connect('xlim_changed', self.mass_view_changed)
            self._updating_plots = False
            canvas.draw_idle()

    def clear_ccs_plot(self, message):
        self.ccs_np = np.empty((0, 2))
        if self.ims_data is not None:
            self.ims_data.converted_ims = None
            self.ims_data.ccs_converter = None
        self.statusBar().showMessage(message)
        self.save_ccs_button.setEnabled(False)
        self.popout_button.setEnabled(False)
        self.update_popup()

    def draw_ccs(self, ax):
        if self.ims_data is not None and not self.ims_data.has_ims:
            self.ccs_ui.widget_child.canvas1.show_empty(
                ax, 'CCS unavailable', 'This file contains no ion-mobility data.')
            return
        ax.clear()
        ax.set_axis_on()
        ax.set_navigate(True)
        if self.ccs_np.size:
            ax.plot(self.ccs_np[:, 0], self.ccs_np[:, 1])
        gas = 'He' if self.ccs_gas_combo.currentData() == 'He' else 'N₂'
        ax.set_xlabel(f'CCS {gas} (Å²)')
        ax.set_ylabel('Normalized intensity')
        charge_label = (f'z={self.charge_input.value()}' if self.charge_input.value() > 0
                        else 'charge not set')
        ax.set_title(f'{self.method_combo.currentText()} · ion m/z {self.target_mz_input.value():g}, '
                     f'{charge_label}')
        self.save_ccs_button.setEnabled(bool(self.ccs_np.size))
        self.popout_button.setEnabled(bool(self.ccs_np.size))

    def update_popup(self):
        if self.ccs_dialog is not None:
            self.draw_ccs(self.ccs_ui.widget_child.canvas1.ax)
            self.ccs_ui.widget_child.canvas1.draw_idle()
            self.ccs_dialog.setWindowTitle(Path(self.fname).name + ' — CCS')

    def auto_popout_changed(self, enabled):
        if enabled:
            self.fig_pop_plot()
        elif self.ccs_dialog is not None:
            self.ccs_dialog.hide()

    def fig_pop_plot(self):
        if not self.ccs_np.size:
            return
        if self.ccs_dialog is None:
            self.ccs_dialog = QDialog(self)
            self.ccs_ui = Ui_child1()
            self.ccs_ui.setupUi(self.ccs_dialog)
        self.update_popup()
        self.ccs_dialog.show()
        self.ccs_dialog.raise_()

    def save_mass_list(self):
        try:
            frame = self.calibration_frame(selected_only=False)
            filename, _ = QFileDialog.getSaveFileName(self, 'Save calibration table',
                                                      str(Path(self.filepath) / 'ccs_calibration.csv'),
                                                      'CSV (*.csv);;TSV (*.tsv)')
            if filename:
                frame.to_csv(filename, index=False, sep='\t' if filename.lower().endswith('.tsv') else ',')
        except (ValueError, OSError) as error:
            self.report_error(error)

    def save_mass_spectrum(self):
        """Save matching mass and drift-time traces from the plotted extraction."""
        if self._mass_view_timer.isActive():
            self.apply_mass_view_range()
        if not self.mass_np.size:
            return
        spectrum = self.mass_np.copy()
        drift_time = self.dt_np.copy()
        default = Path(self.fname).with_name(Path(self.fname).stem + '_ms.dat')
        filename, selected_filter = QFileDialog.getSaveFileName(
            self, 'Save mass and drift-time spectra', str(default),
            'Data (*.dat);;Text (*.txt)',
            options=QFileDialog.Option.DontConfirmOverwrite)
        if not filename:
            return
        path = Path(filename)
        if path.suffix.lower() not in ('.dat', '.txt'):
            path = Path(str(path) + ('.txt' if selected_filter == 'Text (*.txt)' else '.dat'))
        stem = path.stem
        if stem.lower().endswith(('_ms', '_dt')):
            stem = stem[:-3]
        ms_path = path.with_name(stem + '_ms' + path.suffix)
        dt_path = path.with_name(stem + '_dt' + path.suffix)
        exports = [(ms_path, spectrum, 'mz intensity')]
        if drift_time.size:
            exports.append((dt_path, drift_time, 'drift_time_ms intensity'))
        existing = [str(target) for target, _, _ in exports if target.exists()]
        if existing:
            answer = QMessageBox.question(
                self, 'Replace existing spectra?',
                'Replace these existing files?\n\n' + '\n'.join(existing),
                QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                QMessageBox.StandardButton.No)
            if answer != QMessageBox.StandardButton.Yes:
                return
        saved = []
        try:
            for target, data, header in exports:
                np.savetxt(target, data, delimiter='\t', header=header)
                saved.append(target.name)
        except OSError as error:
            detail = f' Already saved: {", ".join(saved)}.' if saved else ''
            self.report_error(f'Could not save {target.name}: {error}.{detail}')
            return
        message = f'Saved: {", ".join(saved)} — {ms_path.parent}'
        if not drift_time.size:
            message += ' (no drift-time data available; mass spectrum only)'
        self.statusBar().showMessage(message)

    def save_mass(self):
        if not self.ccs_np.size:
            return
        gas = self.ccs_gas_combo.currentData()
        suffix = '_ccs_he_d.dat' if gas == 'He' else '_ccs_d.dat'
        default = Path(self.fname).with_name(Path(self.fname).stem + suffix)
        filename, _ = QFileDialog.getSaveFileName(self, 'Save CCS spectrum', str(default),
                                                 'Data (*.dat);;Text (*.txt)')
        if filename:
            try:
                np.savetxt(filename, self.ccs_np, header=f'CCS_{gas}_Angstrom_squared normalized_intensity')
            except OSError as error:
                self.report_error(error)


if __name__ == '__main__':
    app = QApplication(sys.argv)
    window = MyMainForm()
    window.show()
    sys.exit(app.exec())
