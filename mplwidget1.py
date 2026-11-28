# -*- coding: utf-8 -*-
# Author: jjyaking
"""Matplotlib widgets for IMS-MS and CCS plots."""


from PyQt6 import QtWidgets
from PyQt6.QtCore import Qt, QTimer
import numpy as np
from matplotlib.figure import Figure
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.backends.backend_qtagg import NavigationToolbar2QT as NavigationToolbar


class MplWidget1(QtWidgets.QWidget):
    def __init__(self, parent=None):
         QtWidgets.QWidget.__init__(self, parent)
         #self.widget = QtGui.QWidget()
         self.canvas1 = MplCanvas()
         #self.setLayout(QtWidgets.QVBoxLayout())
         self.vbl = QtWidgets.QVBoxLayout()
         self.nav = NavigationToolbar(self.canvas1, self.canvas1)
         self.nav.update()
         #self.nav.setMinimumHeight(40)
         #self.nav.setMaximWidth(400)
         self.nav.setStyleSheet("QToolBar { border: 0px }")
         self.vbl.addWidget(self.nav)
         self.vbl.addWidget(self.canvas1)
         self.setLayout(self.vbl)

         self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)  # 使其接收键盘事件

    def remove_toolbar(self):
        """ 删除工具栏 """
        # 从布局中移除工具栏
        if self.findChild(NavigationToolbar):
            self.vbl.removeWidget(self.nav)
            # Matplotlib retains the toolbar in its canvas and event callbacks.
            # Keep it alive but hidden so later calibration redraws remain valid.
            self.nav.hide()
            self.canvas1.fig.tight_layout() 

    def set_auto_scale_y(self, enabled=True, axes=None, margin=0.05):
        """Fit line intensities in the visible x range (all axes unless specified)."""
        self.canvas1.set_auto_scale_y(enabled, axes, margin)

    def keyPressEvent(self, event):
        if event.key() == Qt.Key.Key_C:  # 按 C 键清除标签
            self.canvas1.clear_texts()

class MplCanvas(FigureCanvas):
    
    def __init__(self):
        self.fig = Figure(dpi=100,tight_layout=True)
        self.fig.subplots_adjust(left=0.05, right=0.98, top=0.98, bottom=0.1)
        self.ax = self.fig.add_subplot(111)
        self.ax.minorticks_on()
        self.ax.tick_params(axis='y', which='minor', left=False)
        FigureCanvas.__init__(self, self.fig)
        FigureCanvas.updateGeometry(self)
        self.mpl_connect("button_press_event", self.on_button_press)
        self.text_obj_list=[]
        self._auto_scale_y = False
        self._scale_axes = None
        self._y_margin = 0.05
        self._dragging = False
        self._scale_timer = QTimer(self)
        self._scale_timer.setSingleShot(True)
        self._scale_timer.timeout.connect(self.rescale_y)
        # Draw events survive Axes.clear() and cover new data and toolbar navigation.
        self.mpl_connect('draw_event', self._schedule_y_scale)
        self.mpl_connect('button_press_event', self._scale_press)
        self.mpl_connect('button_release_event', self._scale_release)

    def show_empty(self, axes, title, message):
        """A quiet empty panel without meaningless default 0–1 axes."""
        axes.clear()
        axes.set_axis_off()
        axes.set_navigate(False)
        axes.text(.5, .57, title, transform=axes.transAxes, ha='center', va='center',
                  fontsize=12, color='#42536a')
        axes.text(.5, .43, message, transform=axes.transAxes, ha='center', va='center',
                  fontsize=9, color='#8591a1', wrap=True)
        self.draw_idle()

    def set_auto_scale_y(self, enabled=True, axes=None, margin=0.05):
        """Enable optional linear y scaling for visible line data, with fractional padding.

        Pass an iterable of axes, or None to include all current/future axes.
        Disabled by default so calibration and popup plots retain their behavior.
        """
        if not np.isfinite(margin) or margin < 0:
            raise ValueError('The y-axis margin must be finite and nonnegative.')
        self._auto_scale_y = bool(enabled)
        self._scale_axes = None if axes is None else tuple(axes)
        self._y_margin = margin
        self._scale_timer.stop()
        self._schedule_y_scale()

    def _scale_press(self, event):
        self._dragging = event.inaxes is not None

    def _scale_release(self, event):
        self._dragging = False
        self._schedule_y_scale()

    def _schedule_y_scale(self, event=None):
        if self._auto_scale_y and not self._dragging:
            self._scale_timer.start(0)

    def rescale_y(self):
        if not self._auto_scale_y or self._dragging:
            return
        changed = False
        axes = self.figure.axes if self._scale_axes is None else self._scale_axes
        for ax in axes:
            if ax not in self.figure.axes or ax.get_yscale() != 'linear':
                continue
            low, high = sorted(ax.get_xlim())
            values = []
            for line in ax.lines:
                if not line.get_visible():
                    continue
                x, y = line.get_data(orig=False)
                mask = np.isfinite(x) & np.isfinite(y) & (x >= low) & (x <= high)
                values.extend(y[mask])
            if values:
                ymin, ymax = float(np.min(values)), float(np.max(values))
                padding = self._y_margin * (ymax - ymin if ymax > ymin else max(abs(ymax), 1.0))
                if ymin == ymax and padding == 0:
                    padding = 0.05 * max(abs(ymax), 1.0)
                limits = (ymin - padding, ymax + padding)
            else:
                limits = (0., 1.)
            if not np.allclose(ax.get_ylim(), limits, rtol=1e-12, atol=1e-12):
                ax.set_ylim(*limits)
                changed = True
        if changed:
            self.draw_idle()

    def on_button_press(self,event):
        """鼠标右键点击事件处理"""
        if event.button == 3:
            if event.dblclick:  # 双击右键
                self.clear_texts()
            elif (event.inaxes is not None and event.inaxes.axison and event.xdata is not None
                  and event.ydata is not None):
                self.text_obj_list.append(event.inaxes.text(event.xdata,event.ydata,'%.2f'%event.xdata,size=10))
                self.draw()    

    def clear_texts(self):
        # A plot refresh clears its axes, but our list may still contain the
        # old labels. Skip those detached artists so they cannot prevent the
        # currently visible labels from being removed.
        labels, self.text_obj_list = self.text_obj_list, []
        for label in labels:
            if label.axes is not None and label in label.axes.texts:
                label.remove()
        self.draw_idle()
