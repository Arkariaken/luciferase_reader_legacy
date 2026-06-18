# -*- coding: utf-8 -*-
"""
Created on Thu Jun  9 17:00:12 2022

@author: moraluca
"""

import tkinter as tk

# from importlib import reload
from gui.root import window_GUI
# reload(gui.root)

##### DOCUMENTATION
def show_documentation():
    # Proper code
    window_documentation = tk.Toplevel(window_GUI)
    window_documentation.configure(bg = '#F9F9F9')
    window_documentation.title('Documentation')
    window_documentation.geometry('1200x600')

    documentation_text = tk.Text(master = window_documentation, 
                            borderwidth=0,
                            width = 120,
                            bg = '#F9F9F9',
                            height=1)
    documentation_text.tag_configure("bold", font="calibri 12 bold")
    
    documentation_text.insert('end', '  Documentation    \n', 'bold') 
    documentation_text.insert('end', '  Main notes: \n', 'bold') 
    documentation_text.insert('end', '  For a file to be opened it is required to have the .txt file with the _pd.xlsx. If there is a _results.xlsx file it will open automatically.\n') 
    documentation_text.insert('end', '  To open an old (.mat) file, just select the option in the dialog window and find the file. This does not requires any of the other files, but information might be lacking.\n') 
    documentation_text.insert('end', '\n') 
    documentation_text.insert('end', '  Settings: \n', 'bold') 
    documentation_text.insert('end', '  You can select the maximum number of molts. Selecting <4 will delete the respective columns. If this is undesired, save the backup results file as your results file.') 
    documentation_text.insert('end', '\n') 
    
    
    documentation_text.configure(state='disabled', font = 'calibri 12')
    documentation_text.pack(expand = True, fill = 'both')