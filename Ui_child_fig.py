# -*- coding: utf-8 -*-
# Author: jjyaking
"""Resizable, CCS-only pop-out plot."""
from PyQt6 import QtWidgets
try:
    from .mplwidget1 import MplWidget1
except ImportError:
    from mplwidget1 import MplWidget1


class Ui_child1:
    def setupUi(self, child1):
        child1.resize(1000, 750)
        child1.setWindowTitle('CCS spectrum')
        layout = QtWidgets.QVBoxLayout(child1)
        self.widget_child = MplWidget1(child1)
        layout.addWidget(self.widget_child)
