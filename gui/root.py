# -*- coding: utf-8 -*-
"""
Created on Thu Jun  9 17:30:05 2022

@author: moraluca
"""

# This is the main code to generate the window with the different features

import tkinter as tk

from fun.default_parameters import compiling

##### Creating the GUI
window_GUI = tk.Tk()
window_GUI.title('PyLuc v1.8.5 [10.12.2023]')
window_GUI.option_add( "*font", "calibri 12" )
window_GUI.configure(bg = '#F9F9F9')

icon_path = None
if compiling: 
    if icon_path is not None:
        window_GUI.iconbitmap(icon_path)


# Creating GUI Commands