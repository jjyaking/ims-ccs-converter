# -*- coding: utf-8 -*-
# Author: jjyaking
"""Load Qt Designer layouts and attach the application's runtime plot behavior."""
from pathlib import Path
import json
import math
from PyQt6 import QtCore, QtGui, QtWidgets, uic

UI_DIRECTORY = Path(__file__).resolve().parent
try:
    from .mplwidget1 import MplWidget1
    from .calibration_ccs_function import SYNAPT_G2_VOLTAGE_FACTOR, wave_amplitude
except ImportError:
    from mplwidget1 import MplWidget1
    from calibration_ccs_function import SYNAPT_G2_VOLTAGE_FACTOR, wave_amplitude


class _CalibrationPlot(MplWidget1):
    """Let the fit panel shrink with the sidebar instead of clipping its axes."""

    def __init__(self):
        super().__init__()
        self.vbl.setContentsMargins(0, 0, 0, 0)
        self.setMinimumHeight(140)
        self.setSizePolicy(QtWidgets.QSizePolicy.Policy.Expanding,
                           QtWidgets.QSizePolicy.Policy.Expanding)

    def sizeHint(self):
        return QtCore.QSize(360, 240)


class _WindowScaler(QtCore.QObject):
    """Scale controls from their original metrics, without cumulative rounding."""

    def __init__(self, form, ui, layout):
        super().__init__(form)
        self.ui = ui
        self.layout = layout
        # Use the Designer window size as the common scaling baseline.
        self.reference_size = QtCore.QSize(form.size())
        self.metrics = None
        form.installEventFilter(self)

    def eventFilter(self, form, event):
        if event.type() == QtCore.QEvent.Type.Show and self.metrics is None:
            control_types = (QtWidgets.QAbstractButton, QtWidgets.QLabel,
                             QtWidgets.QLineEdit, QtWidgets.QAbstractSpinBox,
                             QtWidgets.QTextBrowser, QtWidgets.QTableWidget, QtWidgets.QComboBox)
            self.metrics = []
            for widget in vars(self.ui).values():
                if isinstance(widget, control_types):
                    self.metrics.append((widget, QtGui.QFont(widget.font()),
                                         max(widget.sizeHint().height(), widget.minimumHeight())))
        if self.metrics is not None and event.type() in (
                QtCore.QEvent.Type.Show, QtCore.QEvent.Type.Resize):
            scale = min(form.width() / self.reference_size.width(),
                        form.height() / self.reference_size.height())
            button_font = None
            for widget, original_font, height in self.metrics:
                font = QtGui.QFont(original_font)
                if font.pointSizeF() > 0:
                    font.setPointSizeF(max(8.0, font.pointSizeF() * scale))
                else:
                    font.setPixelSize(max(10, round(font.pixelSize() * scale)))
                widget.setFont(font)
                if widget is self.ui.save_ccs_button:
                    button_font = QtGui.QFont(font)
                if isinstance(widget, (QtWidgets.QAbstractButton,
                                       QtWidgets.QLineEdit,
                                       QtWidgets.QAbstractSpinBox)):
                    widget.setMinimumHeight(round(height * scale))
            self.ui.sync_load_font(button_font)
            self.ui.toffile_name.setFixedHeight(round(28 * scale))
            table = self.ui.mass_list_tableWidget
            for column in range(table.columnCount()):
                table.horizontalHeaderItem(column).setFont(table.font())
            table.verticalHeader().setMinimumSectionSize(round(24 * scale))
            table.verticalHeader().setDefaultSectionSize(round(40 * scale))
            margin = round(10 * scale)
            self.layout.setContentsMargins(margin, margin, margin, margin)
            self.layout.setSpacing(round(8 * scale))
        return super().eventFilter(form, event)


class Ui_Form:
    def setupUi(self, Form):
        uic.loadUi(str(UI_DIRECTORY / 'convert_gui.ui'), Form)
        # Support both MyMainForm's mixin and a standalone Ui_Form instance.
        for name, value in list(vars(Form).items()):
            if isinstance(value, (QtWidgets.QWidget, QtWidgets.QLayout, QtGui.QAction)):
                setattr(self, name, value)

        self.load_menu = QtWidgets.QMenu(self.loadtof_buttom)
        self.load_menu.addAction(self.load_raw_action)
        self.load_menu.addAction(self.load_mzml_action)
        self.loadtof_buttom.setMenu(self.load_menu)
        self.loadtof_buttom.setDefaultAction(self.load_raw_action)
        # A common surface avoids macOS's smaller, square QToolButton appearance.
        self._top_button_style = """
            QPushButton, QToolButton {
                color: #293340; background: #ffffff;
                border: 1px solid #c8ced6; border-radius: 6px;
                padding: 3px 12px;
            }
            QPushButton:hover, QToolButton:hover { background: #f3f6fa; border-color: #9aa8b8; }
            QPushButton:pressed, QToolButton:pressed { background: #e7edf5; }
            QPushButton:focus, QToolButton:focus { border-color: #718eaf; }
            QPushButton:disabled, QToolButton:disabled {
                color: #a1a8b2; background: #f5f6f8; border-color: #dce0e5;
            }
            QToolButton { padding-right: 25px; }
            QToolButton::menu-button {
                width: 19px; border-left: 1px solid #dce0e5;
                subcontrol-origin: border; subcontrol-position: right center;
                border-top-right-radius: 6px; border-bottom-right-radius: 6px;
            }
            QToolButton::menu-arrow { width: 8px; height: 8px; }
        """
        self.sync_load_font()

        self.widget_2figs = self.replace_plot(self.widget_2figs, MplWidget1())
        Form.widget_2figs = self.widget_2figs
        canvas = self.widget_2figs.canvas1
        canvas.fig.clear()
        canvas.ax, canvas.ax_ms = canvas.fig.subplots(2, 1)
        canvas.ax.set_xlabel('Drift time (ms)')
        canvas.ax.set_ylabel('Intensity (a.u.)')
        canvas.ax_ms.set_xlabel('m/z')
        canvas.ax_ms.set_ylabel('Intensity (a.u.)')
        canvas.show_empty(canvas.ax, 'Drift-time distribution',
                          'Load a RAW or mzML file to view your spectra.')
        canvas.show_empty(canvas.ax_ms, 'Mass spectrum',
                          'Select an m/z window after loading.')
        self.widget_2figs.nav.setEnabled(False)
        self.widget_2figs.nav.hide()

        self.widget_figs_fit = self.replace_plot(self.widget_figs_fit, _CalibrationPlot())
        Form.widget_figs_fit = self.widget_figs_fit
        self.widget_figs_fit.remove_toolbar()
        self.widget_figs_fit.canvas1.fig.set_layout_engine('tight')
        fit_canvas = self.widget_figs_fit.canvas1
        fit_canvas.show_empty(fit_canvas.ax, 'Calibration fit',
                              'Load a calibration table to get started.')
        self.mass_list_tableWidget.horizontalHeader().setSectionResizeMode(
            QtWidgets.QHeaderView.ResizeMode.Stretch)

        # Designer stores visible item text; these stable IDs drive the models.
        for index, method in enumerate(('power', 'blend', 'blend_free', 'linear')):
            self.method_combo.setItemData(index, method)
        for index, gas in enumerate(('N2', 'He')):
            self.ccs_gas_combo.setItemData(index, gas)
        self._window_scaler = _WindowScaler(Form, self, self.mainLayout)

    def sync_load_font(self, font=None):
        """Specify the rendering font in QSS, not only QWidget's font property."""
        font = QtGui.QFont(self.save_ccs_button.font() if font is None else font)
        for control in (self.loadtof_buttom, self.save_ms_button, self.save_ccs_button, self.popout_button, self.load_menu,
                        self.load_raw_action, self.load_mzml_action):
            control.setFont(font)
        size = (f'{font.pointSizeF():g}pt' if font.pointSizeF() > 0
                else f'{font.pixelSize()}px')
        family = font.family().replace('\\', '\\\\').replace('"', '\\"')
        # A stylesheet can resolve a tool button's font separately from a push
        # button's native font. An identical explicit rule removes that difference.
        font_rule = (f'QPushButton, QToolButton {{ font-family: "{family}"; '
                     f'font-size: {size}; font-weight: {font.weight()}; }}')
        style = self._top_button_style + font_rule
        for button in (self.loadtof_buttom, self.save_ms_button, self.save_ccs_button, self.popout_button):
            if button.styleSheet() != style:
                button.setStyleSheet(style)

    @staticmethod
    def replace_plot(placeholder, plot):
        plot.setParent(placeholder.parentWidget())
        plot.setObjectName(placeholder.objectName())
        old_item = placeholder.parentWidget().layout().replaceWidget(placeholder, plot)
        del old_item
        placeholder.hide()
        placeholder.deleteLater()
        return plot


class Ui_InstrumentDialog:
    """Load the Designer dialog and populate the current instrument settings."""
    # Only these acquisition parameters are stored in settings files.
    labels = {'w_height': 'IMS wave height (V)', 'w_v': 'Wave velocity (m/s)',
              'P_ims': 'Gas pressure (Pa)', 'T_ims': 'Temperature (K)',
              'lam': 'Wave wavelength (m)', 'L_ims': 'IMS length (m)',
              'm_n2': 'Gas mass (Da)', 'C_EDC': 'EDC coefficient'}

    def setupUi(self, dialog, instrument):
        uic.loadUi(str(UI_DIRECTORY / 'instrument_settings.ui'), dialog)
        self.dialog = dialog
        self.settings_path = str(Path.cwd() / 'instrument_settings.json')
        self.inputs = {}
        for name in self.labels:
            widget = getattr(dialog, 'instrument_' + name + '_input')
            widget.setValue(getattr(instrument, name))
            self.inputs[name] = widget
        factor = getattr(instrument, 'voltage_factor', SYNAPT_G2_VOLTAGE_FACTOR)
        dialog.voltage_factor_slider.setValue(round(factor * 1000))
        self.inputs['w_height'].valueChanged.connect(self.update_amplitude)
        dialog.voltage_factor_slider.valueChanged.connect(self.update_amplitude)
        self.update_amplitude()
        dialog.buttonBox.accepted.connect(dialog.accept)
        dialog.buttonBox.rejected.connect(dialog.reject)
        dialog.load_settings_button.clicked.connect(self.load_settings)
        dialog.save_settings_button.clicked.connect(self.save_settings)

    @property
    def voltage_factor(self):
        return self.dialog.voltage_factor_slider.value() / 1000

    def update_amplitude(self):
        v0 = wave_amplitude(self.inputs['w_height'].value(), self.voltage_factor)
        self.dialog.factor_value_label.setText(f'{self.voltage_factor:.3f}')
        self.dialog.amplitude_label.setText(f'V₀ ≈ {v0:.3f} V')

    def save_settings(self):
        filename, _ = QtWidgets.QFileDialog.getSaveFileName(
            self.dialog, 'Save instrument settings', self.settings_path, 'JSON (*.json)')
        if not filename:
            return
        if not Path(filename).suffix:
            filename += '.json'
        try:
            payload = {'version': 1, 'settings': {
                name: widget.value() for name, widget in self.inputs.items()}}
            Path(filename).write_text(json.dumps(payload, indent=2, allow_nan=False) + '\n', encoding='utf-8')
            self.settings_path = filename
            self.dialog.settings_status.setText(
                f'Saved {Path(filename).name}. The Blend factor applies only to this session.')
        except (OSError, ValueError) as error:
            QtWidgets.QMessageBox.warning(self.dialog, 'Cannot save settings', str(error))

    def load_settings(self):
        filename, _ = QtWidgets.QFileDialog.getOpenFileName(
            self.dialog, 'Load instrument settings', self.settings_path, 'JSON (*.json)')
        if not filename:
            return
        try:
            payload = json.loads(Path(filename).read_text(encoding='utf-8'))
            if not isinstance(payload, dict) or payload.get('version') != 1:
                raise ValueError('Unsupported instrument settings file version.')
            settings = payload.get('settings')
            # Ignore the legacy field so loading a file leaves the slider alone.
            if isinstance(settings, dict):
                settings.pop('voltage_factor', None)
            if not isinstance(settings, dict) or set(settings) != set(self.inputs):
                raise ValueError('Missing or unknown instrument settings.')
            # Validate everything before applying: spin boxes otherwise silently clamp values.
            for name, widget in self.inputs.items():
                value = settings[name]
                if (isinstance(value, bool) or not isinstance(value, (int, float)) or
                        not math.isfinite(value) or not widget.minimum() <= value <= widget.maximum()):
                    raise ValueError(f'Invalid value for {self.labels[name]}.')
            for name, widget in self.inputs.items():
                widget.setValue(settings[name])
            self.settings_path = filename
            self.dialog.settings_status.setText('Loaded: ' + Path(filename).name + ' — click OK to apply.')
        except (OSError, ValueError) as error:
            QtWidgets.QMessageBox.warning(self.dialog, 'Cannot load settings', str(error))
