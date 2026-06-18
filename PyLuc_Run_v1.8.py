# -*- coding: utf-8 -*-
"""
Created on Tue Apr  5 23:38:52 2022

@author: moraluca
"""
# Loading other functions
import os
default_initialdir = os.path.dirname(__file__)
os.chdir(default_initialdir)

# Check if it is the first run
if 'first_run' not in locals(): first_run = True

# lst_arch = who_ls

# Reset
from fun.default_parameters import compiling
if compiling == False:
    from IPython import get_ipython
    # get_ipython().magic('reset_selective -f !first_run')
    _ip = get_ipython()
    if _ip is not None:
        for _v in ['info_df', 'measure_df', 'measure_trend_df', 'stats_df', 'summary_df', 'info_df_samp']:
            _ip.run_line_magic('reset_selective', f'-f {_v}')
    else:
        _g = globals()
        for _v in ['info_df', 'measure_df', 'measure_trend_df', 'stats_df', 'summary_df', 'info_df_samp']:
            _g.pop(_v, None)
    # for varname in lst_arch:
    #     if varname != 'first_run':
    #         get_ipython().magic('reset_selective -f '+varname)
    from fun.default_parameters import compiling
    
from importlib import reload


# Importing libraries
# File management
import os
import re
from datetime import datetime
# Data processing
import numpy as np
import pandas as pd
import scipy.stats as stats
# Plotting
import matplotlib.pyplot as plt
import seaborn as sns
from statannotations.Annotator import Annotator
# GUI elemnts
import tkinter as tk
# from importlib import reload
from matplotlib.widgets import Cursor
import matplotlib.backends.backend_tkagg as tkagg
from itertools import product

# Determining colour roulette
plt_colours = plt.rcParams['axes.prop_cycle'].by_key()['color']
plt_colours.append('#c1cdcd')

if compiling: import pyi_splash

# Loading other functions
default_initialdir = os.path.dirname(__file__)
os.chdir(default_initialdir)

# Loading parameters
from fun.default_parameters import *

# Plot parameters
plt.rcParams.update({'font.size': font_size})

##### FUNCTION LOADING'
import sys
# if 'gui.root' not in sys.modules: first_run = True
import gui.root
if 'gui.root' in sys.modules: 
    if first_run:
        first_run = False
    else:
        reload(gui.root)
window_GUI = gui.root.window_GUI
import gui.documentation
if 'gui.documentation' not in sys.modules: reload(gui.documentation)

#### AUTOMATIC WINDOW SCALING
def geometry_window(window_GUI, monitor = 0, adapt_geometry = True):
    if adapt_geometry:
        if monitor > 0:
            import screeninfo
            screen_width = screeninfo.get_monitors()[monitor-1].width
            screen_height = screeninfo.get_monitors()[monitor-1].height
            screen_x = screeninfo.get_monitors()[monitor-1].x
            screen_y = screeninfo.get_monitors()[monitor-1].y
            window_GUI.geometry(f'{int(screen_width*.99)}x{int(screen_height*.98)}+{screen_x}+{screen_y}')
            (image_width, image_height)  = ((screen_width  - 0.88*buttons_width)/200,
                                            (screen_height - 1.1*buttons_height)/200)
        else:
            screen_width = window_GUI.winfo_screenwidth()
            screen_height = window_GUI.winfo_screenheight()
            window_GUI.geometry(f'{int(screen_width*.95)}x{screen_height}+{0}+{0}')
            (image_width, image_height)  = ((screen_width  - buttons_width )/200,
                                            (screen_height - buttons_height)/200)
    else: 
        (image_width, image_height) = (8.2, 4)
    return image_width, image_height, screen_width, screen_height
        
image_width, image_height, _, _ = geometry_window(window_GUI, monitor, adapt_geometry)


#### DATASET MANAGEMENT
from fun.file_management import dataset_loading, states_array, info_df_loading
from fun.file_management import backwards_reader, annotation_reader, gather_metadata
from fun.file_management import save_file_to_xlsx, save_annotation_to_xlsx

#### CLEANING
def hatch_validation(info_df):
    annotated_worms = (1-info_df.iloc[:,4:4+2*n_molts].isna().astype(int)).sum(axis = 1)>0
    hatchless_worms = info_df.iloc[:,3].isna()
    info_df.loc[annotated_worms&hatchless_worms, 'Hatch'] = 0
    return info_df

#### MEMORY
def save_action(sample_sel):
    global info_df_samp, info_df
    # Create if not in system
    if 'info_df_samp' not in globals():
        info_df_samp = []
        
    # Restart when different sample
    if len(info_df_samp)>0:
        if info_df_samp[-1].name != info_df.index[sample_sel]:
            info_df_samp = []
    
    # Append action
    info_df_samp.append(info_df.iloc[sample_sel].copy())
    
    # Remove if more than 5
    info_df_samp = info_df_samp[-5:]
    
    
def undo_action():
    global info_df_samp, info_df, sample_sel
    if len(info_df_samp)>0:
        if info_df_samp[-1].name == info_df.index[sample_sel]:
            info_df.iloc[sample_sel] = info_df_samp[-1]
            info_df_samp = info_df_samp[:-1]
            create_fig(sample_sel)
            plot_annotation(sample_sel)
    

#### COMPUTING STATISTICS
# Computing periods
def compute_durations():
    global info_df, n_molts
    
    # Ensure all valid worms have a hatched value
    info_df = hatch_validation(info_df)
    
    if info_df.shape[1] > 4+2*n_molts:
        info_df = info_df.iloc[:,:4+2*n_molts]
        # print(info_df.columns)
        
    # Computing the periods for each stage
    period_df = info_df.iloc[:,3:].diff(axis = 1).iloc[:,1:]
    # Computing the periods for each larva
    period_df = period_df.merge(period_df.rolling(2, axis = 1).sum().iloc[:,1::2], 
                    left_index = True, right_index = True,
                    how = 'left', suffixes = ('','_y'))
    period_df.columns = larval_periods
    # Adding the periods
    info_df = info_df.merge(period_df, left_index = True, right_index = True)
        
# Compute molt metrics
def compute_molt_metrics():
    global info_df, n_molts, summary_df, autosave_var, summary_file
    
    # if info_df.shape[1] != 5*n_molts+3:
    compute_durations()
    
    # Compute number of molts
    temp_df = info_df.loc[info_df['is_valid'] == 1]    
    temp_df = 1 - temp_df.isna()
    temp_df['Condition'] = info_df.loc[info_df['is_valid'] == 1, 'Condition']    
    
    sum_df = temp_df.groupby('Condition').sum()
    summary_df = sum_df.iloc[:,list([2])+list(range(4*n_molts+3,5*n_molts+3))]

    # Computing different reasons
    temp_df = pd.concat([info_df['Condition'],pd.get_dummies(info_df['is_valid'], prefix = 'valid').iloc[:,::-1]], axis = 1)
    sum_df = temp_df.groupby('Condition').sum()
    summary_df = pd.concat([summary_df,sum_df], axis = 1)

    if autosave_var.get(): summary_df.to_excel(summary_file, sheet_name = 'summary_df')
    
    
# def compute_sample_metrics():
    


def validate_samples():
    global info_df
    window_validation = tk.Toplevel(window_GUI)
    window_validation.configure(bg = '#F9F9F9')
    window_validation.title('Validation')
    # window_validation.geometry('600x450')
    
    # Wrong order samples
    wrong_order = (info_df.iloc[:,4:2*n_molts+4].values<info_df.iloc[:,3:2*n_molts+3].values).sum(axis = 1)
    wrong_order_samples = info_df.index[wrong_order>0]
    
    # Incomplete molts
    incomplete = (info_df.iloc[:,5:4+2*n_molts:2].isna().values != info_df.iloc[:,4:4+2*n_molts:2].isna().values).sum(1) 
    incomplete_samples = info_df.index[incomplete>0]

    # Missing hatch
    wrong_hatch = info_df['Hatch'].isna()
    wrong_hatch_samples = info_df.index[wrong_hatch]
    
    
    # Skipping a label
    molts_sel = info_df.iloc[:,4:2*n_molts+4]
    t_molts = molts_sel.isna().sum(axis = 1)
    molts_check = [molts_sel.iloc[k,-t_molts[k]:].isna().sum() != t_molts[k] \
                   for k in np.arange(0,t_molts.shape[0])]
    wrong_labelling = info_df.index[molts_check]
    
    # Samples with long periods (to do)
    
    
    info_wrong_order = tk.Label(master = window_validation, 
                                text = 'Samples with wrong order:',
                                width = 60,
                                bg = '#F9F9F9',
                                justify = 'left',
                                anchor = 'nw',
                                height=1)
    info_wrong_order.configure(font="calibri 12 bold")
    info_wrong_order.grid(row = 0, column = 0, sticky = tk.W)#expand = True, fill = 'both')
    
    wrong_order_label = tk.Label(master = window_validation, 
                                text = list(wrong_order_samples),
                                width = 60,
                                bg = '#F9F9F9',
                                justify = 'left',
                                anchor = 'nw',
                                height=int(np.floor(wrong_order_samples.shape[0]/15)+2), 
                                wraplengt=600)
    wrong_order_label.configure(font="courier 12")
    wrong_order_label.grid(row = 1, column = 0, sticky = tk.W)
    
    incomplete_samps = tk.Label(master = window_validation, 
                                text = 'Samples with incomplete molts:',
                                width = 60,
                                bg = '#F9F9F9',
                                justify = 'left',
                                anchor = 'nw',
                                height=1)
    incomplete_samps.configure(font="calibri 12 bold")
    incomplete_samps.grid(row = 2, column = 0, sticky = tk.W)#expand = True, fill = 'both')    
    
    incomplete_label = tk.Label(master = window_validation, 
                                text = list(incomplete_samples),
                                width = 60,
                                bg = '#F9F9F9',
                                justify = 'left',
                                anchor = 'nw',
                                height=int(np.floor(incomplete_samples.shape[0]/15)+2), 
                                wraplengt=600)
    incomplete_label.configure(font="courier 12")
    incomplete_label.grid(row = 3, column = 0, sticky = tk.W)
    
    info_wrong_labelling = tk.Label(master = window_validation, 
                                text = 'Samples missing a labelled state:',
                                width = 60,
                                bg = '#F9F9F9',
                                justify = 'left',
                                anchor = 'nw',
                                height=1)
    info_wrong_labelling.configure(font="calibri 12 bold")
    info_wrong_labelling.grid(row = 4, column = 0, sticky = tk.W)
    
    info_wrong_labelling_label = tk.Label(master = window_validation, 
                                text = list(wrong_labelling),
                                width = 60,
                                bg = '#F9F9F9',
                                justify = 'left',
                                anchor = 'nw',
                                height = int(np.floor(wrong_labelling.shape[0]/15)+2), 
                                wraplengt=600)
    info_wrong_labelling_label.configure(font="courier 12")
    info_wrong_labelling_label.grid(row = 5, column = 0, sticky = tk.W)
    
    info_wrong_hatch = tk.Label(master = window_validation, 
                                text = 'Samples lacking hatch:',
                                width = 60,
                                bg = '#F9F9F9',
                                justify = 'left',
                                anchor = 'nw',
                                height=1)
    info_wrong_hatch.configure(font="calibri 12 bold")
    info_wrong_hatch.grid(row = 6, column = 0, sticky = tk.W)
    
    wrong_hatch_label = tk.Label(master = window_validation, 
                                text = list(wrong_hatch_samples),
                                width = 60,
                                bg = '#F9F9F9',
                                justify = 'left',
                                anchor = 'nw',
                                height = int(np.floor(wrong_hatch_samples.shape[0]/15)+2), 
                                wraplengt=600)
    wrong_hatch_label.configure(font="courier 12")
    wrong_hatch_label.grid(row = 7, column = 0, sticky = tk.W)
    
    warning_label = tk.Label(master = window_validation, 
                                text = 'Please check these samples again.',
                                width = 60,
                                bg = '#F9F9F9',
                                justify = 'left',
                                anchor = 'nw',
                                height=1)
    warning_label.configure(font="calibri 12 bold")
    warning_label.grid(row = 8, column = 0, sticky = tk.W)

# 

def compute_stats():
    global n_molts, info_df, stats_df, stats_file, stats_autosave, group_app
    
    compute_durations()
    
    if ('group_app' in globals()):
        if hasattr(group_app, 'pair_list'):
            stats_df = pd.DataFrame(group_app.pair_list, columns = ['Sample', 'Control'])
        elif ('stats_df' in globals()):
            if (len(stats_df) > 0) :
                stats_df = stats_df[['Sample', 'Control']]
        else:
            print('No data to compute stats')
            
    # if ('stats_df' in globals()):
    #     if (len(stats_df) > 0) :
    #         stats_df = stats_df[['Sample', 'Control']]
    #     else:
    #         stats_df = pd.DataFrame(group_app.pair_list, columns = ['Sample', 'Control'])
    # else:
    #     stats_df = pd.DataFrame(group_app.pair_list, columns = ['Sample', 'Control'])
    
        # Add the controls as new row (New fix by indentation, check!)
        for c_idx, control_sel in enumerate(stats_df['Control'].unique()):
            stats_df.loc[c_idx+1+stats_df.index[-1],:] = [control_sel,control_sel]
    
    # Select valid
    valid_df = info_df[info_df['is_valid'] == 1]
    
    # Select
    valid_df = valid_df.iloc[:,list([0])+list(range(2*n_molts+4,valid_df.shape[1]))]
    
    # Creating columns
    stats_df[valid_df.columns[1:]] = np.nan
    std_df = stats_df.copy()
    pval_df = stats_df.copy()
    diff_df = stats_df.copy()
    ratio_df = stats_df.copy()
    
    # Iterate
    for pair in stats_df.index:
        sample_subset = valid_df[valid_df['Condition'] == stats_df.loc[pair,'Sample']]
        control_subset = valid_df[valid_df['Condition'] == stats_df.loc[pair,'Control']]
        for stage_sel in stats_df.columns[2:]:
            _, pvalue = stats.mannwhitneyu(control_subset[stage_sel], 
                                           sample_subset[stage_sel])
            stats_df.loc[pair,stage_sel]  = sample_subset[stage_sel].mean()
            std_df.loc[pair,stage_sel]  = sample_subset[stage_sel].std()
            pval_df.loc[pair,stage_sel] = pvalue
            diff_df.loc[pair,stage_sel]  = sample_subset[stage_sel].mean()-\
                                           control_subset[stage_sel].mean()
            ratio_df.loc[pair,stage_sel]  = diff_df.loc[pair,stage_sel]/\
                                           control_subset[stage_sel].mean()*100
                                
    stats_df = pd.concat([stats_df, std_df.iloc[:,2:].add_prefix('std_')], axis = 1)
    stats_df = pd.concat([stats_df, pval_df.iloc[:,2:].add_prefix('pval_')], axis = 1)
    stats_df = pd.concat([stats_df, diff_df.iloc[:,2:].add_prefix('difference_')], axis = 1)
    stats_df = pd.concat([stats_df, ratio_df.iloc[:,2:].add_prefix('increment_')], axis = 1)
    
    stats_df = stats_df.drop_duplicates()
            
    if stats_autosave: 
        stats_df.to_excel(stats_file) 
        # Compute molt_metrics
        compute_molt_metrics()


# Define controls 
def define_controls():
    global condition_listbox, controls_listbox, window_controls_selection, \
        include_controls_var
    window_controls_selection = tk.Toplevel(window_GUI)
    window_controls_selection.configure(bg = '#F9F9F9')
    window_controls_selection.title('Define controls')
    
    # Fixing weird elements
    # info_df['Condition'] = info_df['Condition'].str.replace(':','_')
    
    # Check unique conditions
    conditions_unique = info_df['Condition'].unique()
    
    # Creating listbox with conditions
    condition_listbox = tk.Listbox(window_controls_selection)
    # Adding conditions
    for condition in conditions_unique:
        condition_listbox.insert(tk.END, condition)
    # Creating listbox for controls
    controls_listbox = tk.Listbox(window_controls_selection)
    
    # Creating buttons
    listbox_add_button = tk.Button(master = window_controls_selection,
                                        command = add_control,
                                        height = 1,
                                        width = 5,
                                        text = '→')
    
    listbox_remove_button = tk.Button(master = window_controls_selection,
                                    command = remove_control,
                                    height = 1,
                                    width = 5,
                                    text = '←')
    
    listbox_ok_button = tk.Button(master = window_controls_selection,
                                    command = define_groups,
                                    height = 1,
                                    width = 15,
                                    text = 'Select groups')
    
    # Creating labels
    conditions_label = tk.Label(master = window_controls_selection, 
                                       text = 'Conditions', 
                                       bg = '#F9F9F9',
                                       width = 10)
    
    controls_label = tk.Label(master = window_controls_selection, 
                                       text = 'Controls', 
                                       bg = '#F9F9F9',
                                       width = 10)
    
    # Include controls
    include_controls_var = tk.IntVar(master = window_controls_selection)
    include_controls_var.set(0)
    include_controls = tk.Checkbutton(master = window_controls_selection, 
                         text = 'Include controls',
                         variable = include_controls_var,
                         bg = '#F9F9F9',
                         onvalue = 1,
                         offvalue = 0,
                         command = set_include_controls)
        

    # Creating the structure
    conditions_label.grid(row = 0, column = 0, sticky = tk.W)
    controls_label.grid(row = 0, column = 2, sticky = tk.W)
    
    condition_listbox.grid(row = 1, column = 0, rowspan = 5)
    controls_listbox.grid(row = 1, column = 2, rowspan = 5)
    
    listbox_add_button.grid(row = 2, column = 1, padx = 2)
    listbox_remove_button.grid(row = 3, column = 1, padx = 2)
    include_controls.grid(row=7, column=0, columnspan=2, sticky=tk.W)
    listbox_ok_button.grid(row = 7, column = 2, sticky = tk.E)
    return
    
def add_control():
    global condition_listbox, controls_listbox
    control_sel = condition_listbox.get(tk.ANCHOR)
    condition_listbox.delete(tk.ANCHOR)
    controls_listbox.insert(tk.END,control_sel)
    return

def remove_control():
    global condition_listbox, controls_listbox
    control_sel = controls_listbox.get(tk.ANCHOR)
    controls_listbox.delete(tk.ANCHOR)
    condition_listbox.insert(tk.END,control_sel)
    return

def set_include_controls():
    choice = include_controls_var.get()
    return


# And move to groups and stats
class group_selection(tk.Frame):
    global button_statistics, boxplot_stats_check, include_controls_var

    def __init__(self, master):
        tk.Frame.__init__(self, master)
        self.grid()
        self.create_widgets()

    def create_widgets(self):
        self.listbox = dict() # lower case for variable name 
        self.label = dict() # lower case for variable name 
        
        if include_controls_var.get() == 1:
            list_selected = tuple(conditions_unique)
        else:
            list_selected = conditions_selected

        for k_inst, inst in enumerate(controls_selected):
            #textenter = "Select the required output format" + inst
            textenter = inst

            self.label[inst] = tk.Label(self, text=textenter)
            self.label[inst].grid(column = k_inst, row = 0, columnspan=2, sticky=tk.W, padx = 5)

            self.listbox[inst] = tk.Listbox(self, selectmode=tk.MULTIPLE, exportselection=0)
            self.listbox[inst].grid(column = k_inst, row = 1, sticky=tk.W, padx = 5)


            for items in list_selected:
                self.listbox[inst].insert(tk.END,items)

        self.submit_button = tk.Button(self, text="Create groups", command=self.returns)
        self.submit_button.grid(row=7, column=k_inst, sticky=tk.E)
        
        
    def returns(self):
        list_content = []
        list_control = []
        
        if include_controls_var.get() == 1:
            list_selected = tuple(conditions_unique)
        else:
            list_selected = conditions_selected

        for inst in controls_selected:
            cursor_sel = self.listbox[inst].curselection()
            group_sel = [list_selected[k] for k in cursor_sel]
            control_sel = [inst for k in cursor_sel]
            list_content.append(group_sel)
            list_control.append(control_sel)
        
        # Flatten list
        flatten_list_content = [k for ks in list_content for k in ks]
        flatten_list_control = [k for ks in list_control for k in ks]
        self.pair_list = [ks for ks in zip(flatten_list_content, flatten_list_control)]
                
        # Check for unmatched samples
        if len(set(conditions_selected).intersection(set(flatten_list_content))) < len(conditions_selected):
            answer_unmatch = tk.messagebox.askyesno(title = 'Setting groups',
                                        message = 'There are unmatched samples. \n Do you want to continue?')
        else: 
            answer_unmatch = True
            
        # Check for repeated samples
        if len(flatten_list_content) != len(set(flatten_list_content)):
            answer_repeat = tk.messagebox.askyesno(title = 'Setting groups',
                                        message = 'There are samples belonging to two groups. \n Do you want to continue?')
        else: 
            answer_repeat = True
        
        # Define final answer
        answer = answer_unmatch&answer_repeat
        
        if answer:
            self.master.destroy()    
            
            # Allow for further analysis
            button_statistics.config(state='normal')
        
            return self.pair_list
        
def define_groups():
    global condition_listbox, controls_listbox, window_controls_selection, \
         conditions_selected,controls_selected, defined_pairs, group_app
    # Compute the list
    conditions_selected = condition_listbox.get(0,tk.END)
    controls_selected = controls_listbox.get(0,tk.END)
    
    # Skip if no control selected
    if len(controls_selected) == 0: return
    
    # Destroy before window
    window_controls_selection.destroy()
    window_groups_selection = tk.Toplevel(window_GUI)
    window_groups_selection.configure(bg = '#F9F9F9')
    window_groups_selection.title('Define groups')
    group_app = group_selection(window_groups_selection)    
    
    

############################################################################
############################################################################
############################  GUI ##########################################
############################################################################
############################################################################


def create_fig(sample_sel):
    global window_GUI, cursor, fig, plot_trace, canvas, ylim_plot, xlim_plot,\
            xlim_plot_set, image_width, screen_width
                
    ylim_plot_set = ylim_plot.copy()
    if xlim_plot_set[1]<xlim_plot_set[0]: xlim_plot_set = [xlim_plot_set[1], xlim_plot_set[0]]
    fig = plt.figure(figsize = (image_width, image_height),
              dpi = 200)
    plot_trace = fig.add_subplot(111) 
    if plot_scale == 'linear':
        plot_trace.plot(measure_df.columns/time_unit_conversion,measure_df.iloc[sample_sel], color = '#000058', linewidth = plot_linewidth)
    elif plot_scale == 'log':
        plot_trace.semilogy(measure_df.columns/time_unit_conversion,measure_df.iloc[sample_sel], color = '#000058', linewidth = plot_linewidth) 
        if (ylim_plot_set[0] < 5): ylim_plot_set[0] = 5
    plot_trace.set_xlabel('Time')
    plot_trace.set_ylabel('Luminiscence')
    plot_trace.set_ylim(ylim_plot_set)
    plot_trace.set_xlim([x / time_unit_conversion for x in xlim_plot_set])
    plot_trace.set_title('Position: ' + str(info_df.index[sample_sel]) +
                          ', Condition: ' + str(info_df['Condition'][sample_sel]) +
                          ', Sample: ' + str(sample_sel+1) +
                          '/' + str(info_df.shape[0]) )
    plot_trace.grid(alpha = 0.5)
    plt.subplots_adjust(left=0.1, right=.98, top=.93, bottom=0.1)
    
    canvas = tkagg.FigureCanvasTkAgg(fig,
                                master = window_GUI)  
    canvas.draw()
    plt.close()
    
    # placing the canvas on the Tkinter window
    canvas.get_tk_widget().grid(row = 2, column = 0, 
                                rowspan = 21, columnspan=8, 
                                padx=10, pady = 5)#,
                                # rowspan = 2, columnspan = 2)
                                # sticky = tk.N+tk.S+tk.W+tk.E)
    
    cursor = Cursor(plot_trace, horizOn=False, vertOn = True, useblit=True,
                color = 'black', linewidth = cursor_linewidth)
    
    fig.canvas.mpl_connect('button_press_event', lambda event: state_onclick(event))
    fig.canvas.mpl_connect('button_release_event', lambda event: state_offclick(event))
    
def plot_annotation(sample_sel):
    global state_number, ylim_plot, info_df, plot_trace, canvas, n_molts
    
    plot_trace.axvspan(0, info_df.iloc[sample_sel,3], color = 'grey', alpha = 0.3)
    for k_molt in np.arange(0,n_molts):
        plot_trace.axvspan(info_df.iloc[sample_sel,4+2*k_molt], info_df.iloc[sample_sel,5+2*k_molt], 
                           color = plt_colours[k_molt], alpha = 0.4)
    
        canvas.draw()
        
    # Close file
    plt.close()

# Define action of cursor on screen
def state_onclick(event):
    # Select the molt of the event
    global state_number, sample_sel, ylim_plot, info_df, plot_trace, fig, canvas,\
            state_var, xlim_plot_set, xlim_plot, time_unit_conversion, molt_insert,\
            button_adjust_molt, button_insert_molt, state_menu
    if event.inaxes:
        if event.button == 1:
            # Save state
            if enable_undo: save_action(sample_sel)
            
            # Select the time of the event
            time_sel = event.xdata
            
            # Store the value in the info matrix
            if (molt_insert)&(state_number >0):
                if state_number%2:
                    info_df.loc[info_df.index[sample_sel],larval_states[state_number+2:]] = info_df.loc[info_df.index[sample_sel],larval_states[state_number:-2]].values
                    info_df.loc[info_df.index[sample_sel],larval_states[state_number:state_number+2]] = np.nan
                    info_df.loc[info_df.index[sample_sel],larval_states[state_number]] = time_sel
                
                else:  
                    info_df.loc[info_df.index[sample_sel],larval_states[state_number]] = time_sel
                    molt_insert = 0
                    button_adjust_molt.config(relief=tk.SUNKEN, state='disabled')
                    button_insert_molt.config(relief=tk.RAISED, state='normal')
                    state_menu.config(bg = plt_colours[(state_number+1)//2-1])
                
            else:
                info_df.loc[info_df.index[sample_sel],larval_states[state_number]] = time_sel
                    
            # Clear 
            create_fig(sample_sel)
            
            # Plot molt annotation
            plot_annotation(sample_sel)
            
            # Select next event
            state_number = np.mod(state_number+1, len(larval_states))
            
            # Update 
            state_var.set(larval_states[state_number])
            state_label_var.set(info_df.columns[3+state_number]+':\n'+\
                                    str(info_df.iloc[sample_sel, 3+state_number].round(2)))
            state_menu.config(bg = plt_colours[(state_number+1)//2-1])

        elif event.button == 3:
            xlim_plot_set[0] = event.xdata*time_unit_conversion
            
        else:
            pass
        
def state_offclick(event):
    global xlim_plot_set, xlim_plot, sample_sel, time_unit_conversion
    if event.button == 3:
        if event.inaxes:
            xlim_plot_set[1] = event.xdata*time_unit_conversion
            create_fig(sample_sel)
            plot_annotation(sample_sel)
        else:
            xlim_plot_set[1] = xlim_plot[((xlim_plot - xlim_plot_set[0])**2).argmin()]
            create_fig(sample_sel)
            plot_annotation(sample_sel)
    
def restart_plot():
    global xlim_plot_set, xlim_plot, sample_sel, state_number, state_menu
    xlim_plot_set = xlim_plot.copy()
    create_fig(sample_sel)
    plot_annotation(sample_sel)
    state_menu.config(bg = plt_colours[(state_number+1)//2-1])



# Button function
# Set state to Hatch
def restart_state():
    global state_var, highlight_var, state_number, sample_sel, set_hatch_to_zero,\
        state_menu
    if set_hatch_to_zero:
        state_var.set('M1_Entry')
        state_number = 1
        state_menu.config(bg = plt_colours[(state_number+1)//2-1])
    else:
        state_var.set('Hatch')
        state_number = 0
    state_label_var.set(info_df.columns[3+state_number]+':\n'+\
                            str(info_df.iloc[sample_sel, 3+state_number].round(2)))
    valid_var.set(info_df.iloc[sample_sel, 1]) 
    highlight_var.set(info_df.iloc[sample_sel, 2]%2) 

    
# Plot next worm
def plot_worm_next():
    global sample_sel, output_file, info_df, measure_df, highlight_mode, state_menu, state_number
    if enable_undo: save_action(sample_sel)
    if highlight_mode:
        h_subset = info_df.iloc[sample_sel+1:,2]
        next_highlight = h_subset%2 == 1
        if next_highlight.sum()>0:
            sample_sel = info_df.index.get_loc(h_subset[next_highlight].index[0])
        else:
            sample_sel = info_df.shape[0]-1#-2
    else:
        sample_sel = np.mod(sample_sel+1,info_df.shape[0])
    sample_sel_entry.delete(0, tk.END)
    sample_sel_entry.insert(tk.END, sample_sel+1)
    position_sel_entry.delete(0, tk.END)
    position_sel_entry.insert(tk.END, info_df.index[sample_sel])
    restart_plot()
    restart_state()
    set_invalid_menu()
    state_menu.config(bg = plt_colours[(state_number+1)//2-1])
    if autosave_var.get(): save_file_to_xlsx(output_file, info_df, measure_df)
    
# Plot previous worms
def plot_worm_prev():
    global sample_sel, info_df, output_file, measure_df, state_menu, state_number
    if enable_undo: save_action(sample_sel)
    if highlight_mode:
        h_subset = info_df.iloc[:sample_sel,2]
        next_highlight = h_subset%2 == 1
        if next_highlight.sum()>0:
            sample_sel = info_df.index.get_loc(h_subset[next_highlight].index[-1])
        else:
            sample_sel = 0
    else:
        sample_sel = np.mod(sample_sel-1,info_df.shape[0])
    sample_sel_entry.delete(0, tk.END)
    sample_sel_entry.insert(tk.END, sample_sel+1)
    position_sel_entry.delete(0, tk.END)
    position_sel_entry.insert(tk.END, info_df.index[sample_sel])
    restart_plot()
    restart_state()
    set_invalid_menu()
    state_menu.config(bg = plt_colours[(state_number+1)//2-1])
    if autosave_var.get(): save_file_to_xlsx(output_file, info_df, measure_df)

    
# Select worm to plot
def plot_worm_goto():
    global sample_sel, info_df, output_file, measure_df
    if enable_undo: save_action(sample_sel)
    sample_sel = int(sample_sel_entry.get())-1
    sample_sel = min(sample_sel,info_df.shape[0])
    restart_plot()
    restart_state()
    set_invalid_menu()
    sample_sel_entry.delete(0, tk.END)
    sample_sel_entry.insert(tk.END, sample_sel+1)
    position_sel_entry.delete(0, tk.END)
    position_sel_entry.insert(tk.END, info_df.index[sample_sel])
    if autosave_var.get(): save_file_to_xlsx(output_file, info_df, measure_df)

    
# Select worm to plot
def plot_position_goto():
    global sample_sel, info_df, output_file, measure_df
    index_sel = np.where(info_df.index == position_sel_entry.get())[0]
    if len(index_sel) == 1:
        if enable_undo: save_action(sample_sel)
        sample_sel = index_sel[0]
        restart_plot()
        restart_state()
        set_invalid_menu()
        sample_sel_entry.delete(0, tk.END)
        sample_sel_entry.insert(tk.END, sample_sel+1)
        position_sel_entry.delete(0, tk.END)
        position_sel_entry.insert(tk.END, info_df.index[sample_sel])
        if autosave_var.get(): save_file_to_xlsx(output_file, info_df, measure_df)
    
# Clearr all the anotations for the worm
def clear_all_annotations():
    global state_number, state_var, sample_sel, info_df, state_menu
    if enable_undo: save_action(sample_sel)
    if set_hatch_to_zero: 
        state_number = 1
        state_var.set('M1_Entry')
    else:    
        state_number = 0
        state_var.set('Hatch')
    create_fig(sample_sel)
    info_df.iloc[sample_sel,3:] = np.nan
    state_menu.config(bg = plt_colours[(state_number+1)//2-1])

    # if set_hatch_to_zero: state_var.set('M1_Entry')
    # else: state_var.set('Hatch')

    
# Clear a single annotation
def remove_molt():
    global state_number, state_var, sample_sel, info_df, n_molts, state_menu
    if enable_undo: save_action(sample_sel)
    if state_number > 0:
        # Determine total molts
        molts = np.ceil(np.arange(0,2*n_molts+1)/2)
        pts = 4+2*n_molts
        # Define molt
        current_molt = np.ceil(state_number/2)
        # Determine df points
        molt_sel = (molts < current_molt).astype(int).sum()
        next_molt = (molts <= current_molt).astype(int).sum()
        # Shift values
        info_df.iloc[sample_sel,(3+molt_sel):pts-2] = info_df.iloc[sample_sel,(3+next_molt):pts].values
        # Add nans
        info_df.iloc[sample_sel,(pts-2):pts] = np.nan
        if continue_deleting: 
            state_number = int(current_molt)
            set_state_next()

    else:
        info_df.iloc[sample_sel,3+state_number] = np.nan
        if continue_deleting: set_state_next()
    
    state_label_var.set(info_df.columns[3+state_number]+':\n'+\
                            str(info_df.iloc[sample_sel, 3+state_number].round(2)))
    state_menu.config(bg = plt_colours[(state_number+1)//2-1])

    create_fig(sample_sel)
    plot_annotation(sample_sel)


# Select state
def set_state(choice):
    global state_number, state_var, state_menu, larval_states, plt_colours
    choice = state_var.get()
    state_number = larval_states.index(choice)
    state_label_var.set(info_df.columns[3+state_number]+':\n'+\
                            str(info_df.iloc[sample_sel, 3+state_number].round(2)))
    state_menu.config(bg = plt_colours[(state_number+1)//2-1])
        
# Select state
def button_insert_molt_fun():
    global molt_insert, button_adjust_molt, button_insert_molt
    molt_insert = 1
    button_insert_molt.config(relief=tk.SUNKEN, state='disabled')
    button_adjust_molt.config(relief=tk.RAISED, state='normal')
    
def button_adjust_molt_fun():
    global molt_insert, button_adjust_molt, button_insert_molt
    molt_insert = 0
    button_adjust_molt.config(relief=tk.SUNKEN, state='disabled')
    button_insert_molt.config(relief=tk.RAISED, state='normal')

        
        
# Define scale
def set_plot_scale():
    global plot_scale, ylim_plot
    if plot_scale == 'linear': 
        plot_scale = 'log'
        if ylim_plot[0] < 0: ylim_plot[0] = 1 
    elif plot_scale == 'log': 
        plot_scale = 'linear'
        if ylim_plot[0] == 1: ylim_plot[0] = 0 
    create_fig(sample_sel)
    plot_annotation(sample_sel)
        
# Define validity of point
def set_validity():
    global state_number, info_df, invalid_var, invalid_var_options
    choice = valid_var.get()
    info_df.iloc[sample_sel, 1] = choice
    if valid_var.get() == 1:
        invalid_menu.configure(state='disabled')
        invalid_var.set(invalid_var_options[0])
    else:
        invalid_menu.configure(state='normal')
        invalid_var.set(invalid_var_options[1])
    
# Select state
def set_invalid_reasons(choice):
    global info_df, invalid_var, invalid_var_options
    choice = invalid_var.get()
    info_df.iloc[sample_sel, 1] = int(choice[1:3])
    # state_number = invalid_var_options.index(choice)
    
def set_invalid_menu():
    global info_df, invalid_var, invalid_var_options, sample_sel
    invalid_var.set(invalid_var_options[1-info_df.iloc[sample_sel,1]])
    if valid_var.get() == 1:
        invalid_menu.configure(state='disabled')
    else:
        invalid_menu.configure(state='normal')
        
        
# Define validity of point
def set_highlight():
    global state_number, info_df, highlight_var
    choice = highlight_var.get()
    info_df.iloc[sample_sel, 2] = choice
    
# Define validity of point
def set_highlight_mode():
    global state_number, info_df, highlight_mode_var, highlight_mode
    choice = highlight_mode_var.get()
    highlight_mode = choice
    
    
# Define validity of point
def set_autosave():
    global info_df
    choice = autosave_var.get()
    
def visualise_heatmaps():
    global info_df, xlim_heatmap, vheatmap, xlim0_entry, xlim1_entry,\
        vlim0_entry, vlim1_entry, colormap, parula_map, colormaps_var,\
        plot_hm_current_sample, plot_hm_current_sample_var, addition_time,\
        plot_addition, plot_addition_time_var, alignment_state, alignment_state_var, \
        exporting_extension, image_formats_var, image_formats, condition_sel_var
    
    # Create window
    window_heatmap_plot = tk.Toplevel(window_GUI)
    window_heatmap_plot.configure(bg = '#F9F9F9')
    window_heatmap_plot.title('Heatmap visualisation')
    
    condition_sel_var = tk.StringVar(master = window_GUI)
    condition_sel_var.set('Empty')
    
    def heatmap_select():
        info_df_hm = info_df.copy()
        measure_detrend_df_hm = measure_detrend_df.copy()
        if plot_hm_current_sample: 
            info_df_hm = info_df_hm.iloc[:sample_sel,:]
            measure_detrend_df_hm = measure_detrend_df_hm.iloc[:sample_sel,:]
        if hatch_alignment: info_df_hm.iloc[:,3:] = (info_df_hm.iloc[:,3:].T - info_df_hm.iloc[:,3]).T
        
        # condition_sel = info_df_hm['Condition'].unique()[0]
        condition_sums = info_df.groupby('Condition').sum()
        condition_sums = condition_sums[condition_sums['is_valid']!=0]
        
        if condition_sel_var.get() == 'Empty':
            condition_sel = condition_sums[condition_sums['is_valid'] == condition_sums['is_valid'].min()].index[0]
        else:
            condition_sel = condition_sel_var.get()
            
        condition_sel_var.set(condition_sel)
    
        # Create subplot
        measure_condition = measure_detrend_df_hm.loc[info_df_hm['Condition'] == condition_sel]
        info_condition = info_df.loc[info_df['Condition'] == condition_sel]
        info_condition_hm = info_df_hm.loc[info_df_hm['Condition'] == condition_sel]
        
        # Remove not valid
        measure_condition = measure_condition.loc[info_condition['is_valid'] == 1]
        info_condition = info_condition.loc[info_condition['is_valid'] == 1]
        info_condition_hm = info_condition_hm.loc[info_condition_hm['is_valid'] == 1]
        
        # Aligment
        # state_sort = info_condition_hm[alignment_state].argsort().argsort().argsort()
        state_sort = info_condition_hm[alignment_state]
        state_sort[state_sort.isna()] = state_sort.max()+1
        state_sort = state_sort.argsort()
        measure_sort = measure_condition.iloc[state_sort]
        # measure_sort.columns = np.round((measure_sort.columns/time_unit_conversion).astype(float),0)
        # measure_sort.columns = (measure_sort.columns/time_unit_conversion).astype(int)
        measure_sort.columns = np.round(measure_sort.columns/time_unit_conversion,0).astype(int)
    
        info_condition = info_condition.iloc[state_sort]
        
        # Correct
        if hatch_alignment:
            heatmap_mat = np.zeros(measure_condition.shape)
        
            for k_hm in np.arange(0, heatmap_mat.shape[0]):
                arg_start = (measure_df.columns/time_unit_conversion<info_condition.iloc[k_hm,3]).sum()
                if arg_start == 0: 
                    heatmap_mat[k_hm,:] = measure_sort.iloc[k_hm,arg_start:]
                else:
                    heatmap_mat[k_hm,:-arg_start] = measure_sort.iloc[k_hm,arg_start:]
        else:
            heatmap_mat = measure_sort.values
                
        heatmap_mat = pd.DataFrame(data = heatmap_mat, 
                                   index = measure_sort.index,
                                   columns = measure_sort.columns)
        
        return heatmap_mat, measure_sort, condition_sums, state_sort, info_condition, condition_sel
    
    heatmap_mat, measure_sort, condition_sums, state_sort, info_condition, condition_sel = \
        heatmap_select()
        
    
    # Setting molts
    xlim_label = tk.Label(master = window_heatmap_plot,
                          text = 'Time limits',
                          bg = '#F9F9F9')
    
    xlim0_entry = tk.Entry(master = window_heatmap_plot, width = 8, 
                            justify='center')
    xlim0_entry.insert(tk.END, int(xlim_heatmap[0]/sampling_frequency))
    xlim1_entry = tk.Entry(master = window_heatmap_plot, width = 8, 
                            justify='center')
    xlim1_entry.insert(tk.END, int(xlim_heatmap[1]/sampling_frequency))
    
    vlim_label = tk.Label(master = window_heatmap_plot,
                          text = 'Scale limits',
                          bg = '#F9F9F9')
    
    vlim0_entry = tk.Entry(master = window_heatmap_plot, width = 8, 
                            justify='center')
    vlim0_entry.insert(tk.END, vheatmap[0])
    vlim1_entry = tk.Entry(master = window_heatmap_plot, width = 8, 
                            justify='center')
    vlim1_entry.insert(tk.END, vheatmap[1])
    
    def set_colormap(choice):
        global colormaps_var, colormaps, colormap, parula_map
        colormap = colormaps_var.get()
        colormaps_var.set(colormap)
        if colormap == 'parula': colormap = parula_map
        # state_number = invalid_var_options.index(choice)
        
    # Setting colormap
    colormaps = ['gray', 'parula']
    colormaps_label = tk.Label(master = window_heatmap_plot,
                            text = 'Colormap',
                            bg = '#F9F9F9')
    colormaps_var = tk.StringVar(master = window_GUI)
    if colormap == parula_map: colormaps_var.set('parula')
    else: colormaps_var.set(colormap)
    colormaps_menu = tk.OptionMenu(window_heatmap_plot, 
                                colormaps_var, 
                                *colormaps,
                                command = set_colormap)   
    
    # Setting sample
    def set_condition_sel(choice):
        global info_df, condition_sel_var, condition_sel, condition_sums
        condition_sel = condition_sel_var.get()
        condition_sel_var.set(condition_sel)
        # state_number = invalid_var_options.index(choice)
        
    condition_sel_label = tk.Label(master = window_heatmap_plot,
                            text = 'Select condition',
                            bg = '#F9F9F9')
    condition_sel_var.set(condition_sel)
    condition_sel_menu = tk.OptionMenu(window_heatmap_plot, 
                                condition_sel_var, 
                                *list(condition_sums.index),
                                command = set_condition_sel)
    
    # Setting formats
    def set_image_formats(choice):
        global info_df, image_formats_var, image_formats, exporting_extension
        exporting_extension = image_formats_var.get()
        image_formats_var.set(exporting_extension)
        # state_number = invalid_var_options.index(choice)
        
    image_formats = ['.pdf', '.png', '.eps', '.jpg']
    image_formats_label = tk.Label(master = window_heatmap_plot,
                            text = 'Select image format',
                            bg = '#F9F9F9')
    image_formats_var = tk.StringVar(master = window_GUI)
    image_formats_var.set(exporting_extension)
    image_formats_menu = tk.OptionMenu(window_heatmap_plot, 
                                image_formats_var, 
                                *image_formats,
                                command = set_image_formats)
    
    # Setting alignment
    def set_heatmap_alignment(choice):
        global alignment_state_var, larval_states, alignment_state
        alignment_state = alignment_state_var.get()
        alignment_state_var.set(alignment_state)
        # state_number = invalid_var_options.index(choice)
    
    alignment_state_label = tk.Label(master = window_heatmap_plot,
                            text = 'Select alignment',
                            bg = '#F9F9F9')
    alignment_state_var = tk.StringVar(master = window_GUI)
    alignment_state_var.set(larval_states[1])
    alignment_state_menu = tk.OptionMenu(window_heatmap_plot, 
                                alignment_state_var, 
                                *larval_states,
                                command = set_heatmap_alignment)
    
    def set_plot_hm_current_sample():
        global plot_hm_current_sample, plot_hm_current_sample_var
        plot_hm_current_sample = plot_hm_current_sample_var.get()
        
    plot_hm_current_sample_var = tk.IntVar(master = window_GUI)
    plot_hm_current_sample_var.set(plot_hm_current_sample) 
    plot_hm_current_sample_check = tk.Checkbutton(master = window_heatmap_plot,
                                 text = 'Plot until \n current sample',
                                 variable = plot_hm_current_sample_var,
                                 bg = '#F9F9F9',
                                 onvalue = 1,
                                 offvalue = 0,
                                 width = 20,
                                 command = set_plot_hm_current_sample)
    
    def set_plot_addition_time_check():
        global plot_addition, plot_addition_time_var
        plot_addition = plot_addition_time_var.get()
        
    plot_addition_time_var = tk.IntVar(master = window_GUI)
    plot_addition_time_var.set(plot_addition) 
    plot_addition_time_check = tk.Checkbutton(master = window_heatmap_plot,
                                 text = 'Plot addition',
                                 variable = plot_addition_time_var,
                                 bg = '#F9F9F9',
                                 onvalue = 1,
                                 offvalue = 0,
                                 width = 20,
                                 command = set_plot_addition_time_check)
    
    def hmplot():
        global xlim0_entry, xlim1_entry, vlim0_entry, vlim1_entry, colormap
        heatmap_mat, measure_sort, condition_sums, state_sort, info_condition, condition_sel = \
            heatmap_select()
            
        xlim_heatmap = [float(xlim0_entry.get())*sampling_frequency, 
                        float(xlim1_entry.get())*sampling_frequency]
        vheatmap = [float(vlim0_entry.get()), float(vlim1_entry.get())]
        
        # Plotting
        fig = plt.figure(figsize = (4,2.8),dpi = 200)
        ax = fig.add_subplot(111)
        sns.heatmap(heatmap_mat, ax = ax, cmap = colormap,
                    vmax = vheatmap[0], vmin = vheatmap[1],
                    xticklabels = 10*sampling_frequency,
                    yticklabels = measure_sort.index)
        if (plot_addition) & ~np.isnan(addition_time):
            plt.axvline(addition_time*sampling_frequency, color = 'red')
        plt.xlabel('Time')
        plt.xlim([xlim_heatmap[0], xlim_heatmap[1]])
        plt.yticks(rotation = 0)
        plt.title('Condition: ' + condition_sel + ', n = ' + str(measure_sort.shape[0]))
        
        plt.tight_layout()
        

        # Create canvas
        canvas = tkagg.FigureCanvasTkAgg(fig, window_heatmap_plot)                
        canvas.get_tk_widget().grid(column = 0, row = 0, columnspan = 12, rowspan = 1)   
        
    hmplot()
    
    def generate_heatmaps_hm():
        global generate_heatmaps, xlim0_entry, xlim1_entry, vlim0_entry, vlim1_entry,\
            xlim_heatmap, vheatmap, colormap, colormaps_var
        heatmap_mat, measure_sort, condition_sums, state_sort, info_condition, condition_sel = \
            heatmap_select()
        xlim_heatmap = [float(xlim0_entry.get())*sampling_frequency, 
                        float(xlim1_entry.get())*sampling_frequency]
        vheatmap = [float(vlim0_entry.get()), float(vlim1_entry.get())]
        colormap = colormaps_var.get()
        if colormap == 'parula': colormap = parula_map
        print('Generating heatmaps')
        generate_heatmaps()
        
    def generate_single_hm():
        global xlim0_entry, xlim1_entry, vlim0_entry, vlim1_entry, colormap
        heatmap_mat, measure_sort, condition_sums, state_sort, info_condition, condition_sel = \
            heatmap_select()
            
        xlim_heatmap = [float(xlim0_entry.get())*sampling_frequency, 
                        float(xlim1_entry.get())*sampling_frequency]
        vheatmap = [float(vlim0_entry.get()), float(vlim1_entry.get())]
        
        # Plotting
        fig = plt.figure(figsize = (4,2.8),dpi = 200)
        ax = fig.add_subplot(111)
        sns.heatmap(heatmap_mat, ax = ax, cmap = colormap,
                    vmax = vheatmap[0], vmin = vheatmap[1],
                    xticklabels = 10*sampling_frequency,
                    yticklabels = measure_sort.index)
        if (plot_addition) & ~np.isnan(addition_time):
            plt.axvline(addition_time*sampling_frequency, color = 'red')

        # Create canvas
        canvas = tkagg.FigureCanvasTkAgg(fig, window_heatmap_plot)                
        canvas.get_tk_widget().grid(column = 0, row = 0, columnspan = 12, rowspan = 1)   
        
        plt.xlabel('Time')
        plt.xlim(xlim_heatmap)
        plt.yticks(rotation = 0)
        plt.title('Condition: ' + condition_sel + ', n = ' + str(measure_sort.shape[0]))
        plt.savefig(os.path.join(main_dir, heatmap_folder, 'Heatmap_'+
                                 condition_sel + '_Alignment_'+
                                 alignment_state + '_Hatch_' +
                                 str(bool(hatch_alignment)) + exporting_extension), dpi = 300)
        plt.close()
        
    xlim0_entry.bind(keys_action[0], lambda event:hmplot())
    xlim1_entry.bind(keys_action[0], lambda event:hmplot())
    vlim0_entry.bind(keys_action[0], lambda event:hmplot())
    vlim1_entry.bind(keys_action[0], lambda event:hmplot())
    
    replot_button = tk.Button(master = window_heatmap_plot,
                        command = hmplot,
                        bg = '#CAEEC2', 
                        height = 2,
                        width = 20,
                        pady = 0,
                        padx = 2,
                        text = "Replot")
    
    generate_single_hm_button = tk.Button(master = window_heatmap_plot,
                        command = generate_single_hm,
                        bg = '#ADD8E6', 
                        height = 1,
                        width = 20,
                        pady = 0,
                        padx = 2,
                        text = "Generate heatmap")
    
    generate_hm_button = tk.Button(master = window_heatmap_plot,
                        command = generate_heatmaps_hm,
                        bg = '#FFEFD8', 
                        height = 1,
                        width = 20,
                        pady = 0,
                        padx = 2,
                        text = "Generate all heatmaps")
    
    
    
    colormaps_menu.config(width = 14, anchor='w')
    colormaps_label.grid(row = 1,column =2, columnspan = 2, sticky = tk.W)
    colormaps_menu.grid(row = 2,column =2, columnspan = 2, sticky = tk.W)
    
    condition_sel_menu.config(width = 14, anchor='w')
    condition_sel_label.grid(row = 1,column =4, columnspan = 2, sticky = tk.W)
    condition_sel_menu.grid(row = 2,column =4, columnspan = 2, sticky = tk.W)
    
    alignment_state_menu.config(width = 14, anchor='w')
    alignment_state_label.grid(row = 3,column =2, columnspan = 2, sticky = tk.W)
    alignment_state_menu.grid(row = 4,column =2, columnspan = 2, sticky = tk.W)
    
    image_formats_menu.config(width = 14, anchor='w')
    image_formats_label.grid(row = 3,column =4, columnspan = 2, sticky = tk.W)
    image_formats_menu.grid(row = 4,column =4, columnspan = 2, sticky = tk.W)
    
    plot_addition_time_check.grid(row = 2,column =6, columnspan = 2, sticky = tk.W)
    
    plot_hm_current_sample_check.grid(row = 3,column =6, columnspan = 2, 
                                      rowspan = 2, sticky = tk.W)
    
    xlim_label.grid(row = 1,column  =9, columnspan = 1)
    xlim0_entry.grid(row = 2,column =9, padx = 4, sticky = tk.E)
    xlim1_entry.grid(row = 2,column =10, padx = 4, sticky = tk.W)
    
    vlim_label.grid(row = 3,column  =9, columnspan = 1)
    vlim0_entry.grid(row = 4,column =9, padx = 4, sticky = tk.E)
    vlim1_entry.grid(row = 4,column =10, padx = 4, sticky = tk.W)
    
    replot_button.grid(row = 1,column =11, rowspan = 2, sticky= tk.W)
    generate_single_hm_button.grid(row = 3,column =11, rowspan = 1, pady = 3,sticky= tk.NW)  
    generate_hm_button.grid(row = 4,column =11, rowspan = 1, pady = 3,sticky= tk.NW)  
    
# Generating heatmaps
def generate_heatmaps():
    global measure_detrend_df, info_df, exporting_extension, xlim_heatmap, vheatmap,\
        colormap, plot_hm_current_sample, addition_time, plot_addition, \
        plot_addition_time_var
            
    info_df_hm = info_df.copy()
    measure_detrend_df_hm = measure_detrend_df.copy()
    if plot_hm_current_sample: 
        info_df_hm = info_df_hm.iloc[:sample_sel,:]
        measure_detrend_df_hm = measure_detrend_df_hm.iloc[:sample_sel,:]
    if hatch_alignment: info_df_hm.iloc[:,3:] = (info_df_hm.iloc[:,3:].T - info_df_hm.iloc[:,3]).T

    for condition_sel in info_df_hm['Condition'].unique():
        # Create subplot
        measure_condition = measure_detrend_df_hm.loc[info_df_hm['Condition'] == condition_sel]
        info_condition = info_df.loc[info_df['Condition'] == condition_sel]
        info_condition_hm = info_df_hm.loc[info_df_hm['Condition'] == condition_sel]
        
        # Remove not valid
        measure_condition = measure_condition.loc[info_condition['is_valid'] == 1]
        info_condition = info_condition.loc[info_condition['is_valid'] == 1]
        info_condition_hm = info_condition_hm.loc[info_condition_hm['is_valid'] == 1]
        
        # Aligment
        # state_sort = info_condition_hm[alignment_state].argsort()
        state_sort = info_condition_hm[alignment_state]
        state_sort[state_sort.isna()] = state_sort.max()+1
        state_sort = state_sort.argsort()
        measure_sort = measure_condition.iloc[state_sort]
        # measure_sort.columns = np.round((measure_sort.columns/time_unit_conversion).astype(float),0)
        # measure_sort.columns = (measure_sort.columns/time_unit_conversion).astype(int)
        measure_sort.columns = np.round(measure_sort.columns/time_unit_conversion,0).astype(int)

        info_condition = info_condition.iloc[state_sort]
        
        # Plotting
        plt.figure()
               
        # Correct
        if hatch_alignment:
            heatmap_mat = np.zeros(measure_condition.shape)

            for k_hm in np.arange(0, heatmap_mat.shape[0]):
                arg_start = (measure_df.columns/time_unit_conversion<info_condition.iloc[k_hm,3]).sum()
                if arg_start == 0: 
                    heatmap_mat[k_hm,:] = measure_sort.iloc[k_hm,arg_start:]
                else:
                    heatmap_mat[k_hm,:-arg_start] = measure_sort.iloc[k_hm,arg_start:]   
                
            heatmap_mat = pd.DataFrame(data = heatmap_mat, 
                                       index = measure_sort.index,
                                       columns = measure_sort.columns)
            sns.heatmap(heatmap_mat, robust = False, cmap = colormap,
                vmin = vheatmap[0], vmax = vheatmap[1],
                xticklabels = 10*sampling_frequency,
                yticklabels = measure_sort.index)
                
        else:
            sns.heatmap(measure_sort, robust = False, cmap = colormap,
                    vmin = vheatmap[0], vmax = vheatmap[1],
                    xticklabels = 10*sampling_frequency,
                    yticklabels = measure_sort.index)
            
            # sns.heatmap(measure_sort, robust = False, cmap = 'gray',
            #             vmin = vheatmap[0], vmax = vheatmap[1],
            #             xticklabels = 10*sampling_frequency)

        if (plot_addition) & ~np.isnan(addition_time):
            plt.axvline(addition_time*sampling_frequency, color = 'red')
        plt.xlabel('Time')
        plt.xlim(xlim_heatmap)
        plt.yticks(rotation = 0)
        plt.title('Condition: ' + condition_sel + ', n = ' + str(measure_sort.shape[0]))
        plt.savefig(os.path.join(main_dir, heatmap_folder, 'Heatmap_'+
                                 condition_sel + '_Alignment_'+
                                 alignment_state + '_Hatch_' +
                                 str(bool(hatch_alignment)) + exporting_extension), dpi = 300)
        plt.close()
        
def generate_barplot():
    global summary_df, conditions_selected, exporting_extension, barplot_plot_on_var,\
        barplot_percentage_var
    # Compute molt_metrics
    compute_molt_metrics()
    
    # Defining what to plot
    if barplot_plot_on_var.get() == 'Molts':
        n_total = summary_df['Hatch']
        # Compute
        temp_df = summary_df.loc[:,~summary_df.columns.str.contains('valid')]
        temp_df = temp_df.iloc[:,::-1].diff(axis = 1)
        temp_df[temp_df == 0] = np.nan
        temp_df.iloc[:,0] = 0
        # Count molts
        prev_molts = temp_df.iloc[:,1:].sum(axis = 1)
        temp_df[temp_df.isna()] = 0
        temp_df.iloc[:,0] = n_total- prev_molts
        
        # Replace names
        temp_df.columns = temp_df.columns.str.replace('L','')
        temp_df = temp_df.rename(columns = {'Hatch': '0'})
        temp_df.columns = temp_df.columns.astype(int)
        
        # Remove worms with zero samples
        temp_df = temp_df.loc[:,temp_df.sum()>0]
        
        # Reverse order
        temp_df = temp_df.iloc[:,::-1]
        
        legend_title = 'Number of molts'
        
    elif barplot_plot_on_var.get() == 'Valid':
        # Compute
        temp_df = summary_df.loc[:,summary_df.columns.str.contains('valid')]
        valid_worms = temp_df.columns.isin(['valid_1'])
        
        temp_df = pd.concat([temp_df.loc[:,valid_worms].sum(axis = 1), 
                   temp_df.loc[:,~valid_worms].sum(axis = 1)], axis = 1)
        temp_df.columns = ['Valid','Not Valid']
        n_total = temp_df.sum(axis = 1)
        
        legend_title = 'Total validity'

    elif barplot_plot_on_var.get() == 'Classes':
        temp_df = summary_df.loc[:,summary_df.columns.str.contains('valid')]
        classes_valid = -(temp_df.columns.str.replace('valid_','').astype(int)-1)
        temp_df.columns = [invalid_var_options[k][5:] for k in classes_valid]
        n_total = temp_df.sum(axis = 1)

        legend_title = 'Categories'

    elif barplot_plot_on_var.get() == 'Dead':
        temp_df = pd.concat([summary_df.loc[:,summary_df.columns.isin(['valid_1'])], 
           summary_df.loc[:,summary_df.columns.isin(['valid_-1'])]], axis = 1)
        
        temp_df.columns = ['Alive','Dead']
        n_total = temp_df.sum(axis = 1)

        legend_title = 'Dead worms'
        
    elif barplot_plot_on_var.get() == 'Sub 4M':
        temp_df = summary_df.loc[:,summary_df.columns.isin(['L4','valid_1'])].diff(axis = 1)
        temp_df['L4'] = summary_df['L4']
        
        temp_df.columns = ['4 molts','<4 molts']
        n_total = temp_df.sum(axis = 1)
        
        temp_df = temp_df.iloc[:,::-1]
        
        legend_title = 'Sub 4 molts'
    
    if barplot_percentage_var.get():
        temp_df = ((temp_df.T/n_total).T*100).round(1)
        yaxis_label = 'Percentage'
    else:
        yaxis_label = 'Number of worms'
        
    temp_df = temp_df.loc[list(conditions_selected),:]
    
    # Create window
    window_barplot_plot = tk.Toplevel(window_GUI)
    window_barplot_plot.configure(bg = '#F9F9F9')
    window_barplot_plot.title('Number of molts')
    
    # Create a button to save
    wset_molts_button = tk.Button(master = window_barplot_plot,
                            command = save_boxplot,
                            height = 1,
                            width = 10,
                            pady = 5,
                            padx = 5,
                            text = "Save barplot")
    
    # Create figure
    fig_barplot = plt.figure(figsize = (6, 3),
      dpi = 200)
    barplot_subplot = fig_barplot.add_subplot(111)
    temp_df.plot(kind='bar', stacked = True, ax = barplot_subplot,
                        legend = True, color = plt_colours[:temp_df.shape[1]][::-1])
    plt.xlabel('Condition')
    plt.ylabel(yaxis_label)
    barplot_subplot.legend(bbox_to_anchor=(1.02, 1), loc='upper left', borderaxespad=0,
                           title = legend_title)

    plt.tight_layout()

    if boxplot_autosave_var.get()==1:
        fig_barplot.savefig(os.path.join(main_dir, boxplot_folder, 'Barplot_'+
                                         barplot_plot_on_var.get() +'_Auto_' + 
                                         str(datetime.now()).split('.')[0].replace('-', '_').replace(':', '_').replace(' ', '__')+
                                         exporting_extension), 
                                        dpi = 300)
            
    # Embed
    canvas = tkagg.FigureCanvasTkAgg(fig_barplot,
                            master = window_barplot_plot)  
    canvas.draw()
    plt.close()
    
    
    # placing the canvas on the Tkinter window
    canvas.get_tk_widget().grid(row = 0, column = 0, 
                                padx=10, pady = 5)
    
    # # creating the Matplotlib toolbar
    # toolbar = tkagg.NavigationToolbar2Tk(canvas,
    #                                      window_boxplot_plot)
    # toolbar.update()
    
    # canvas.get_tk_widget().grid(row = 0, column = 0, 
    #                             padx=10, pady = 5)
    
    wset_molts_button.grid(column = 0, row = 3, sticky = tk.SE)
    
        
def generate_boxplot():
    global info_df, conditions_selected, state_sel, fig_boxplot, \
        boxplot_autosave_var, boxplot_folder, main_dir, stats_df, \
        boxplot_plot_stats, stats_alpha, exporting_extension, molts_to_plot, \
        boxplot_set_group, boxplot_set_0, boxplot_stats_var, \
        boxplot_selection_var,boxplot_shift_var
        
    # States to plot
    state_def = ['M', 'I', 'L']
    stage_def = np.arange(1,molts_to_plot+1).astype(str)
    
    # Compute durations
    #if info_df.shape[1] != 5*n_molts+3: 
    compute_durations()
    
        
    # Select valid
    if (boxplot_stats_var.get()) & ('stats_df' not in globals()):  compute_stats()
    if 'stats_df' in globals():
        if (boxplot_stats_var.get()) & (len(stats_df) == 0):  compute_stats()
    
    # Creating subset
    subset_selected = info_df.loc[(info_df['Condition'].isin(conditions_selected))&
                                  (info_df['is_valid']==1)]
    subset_selected = subset_selected.iloc[:,[0]+list(range(4+2*n_molts,subset_selected.shape[1]))]
    
    # Shifting
    # subset_selected.iloc[:,1:2*n_molts+1].loc[~subset_selected['Condition'].isin(stats_df['Control'].unique())]
    if boxplot_shift_var.get() != 0:
        colnames = [y+x for x,y in product(stage_def, state_def)]
        subset_selected.loc[~subset_selected['Condition'].isin(stats_df['Control'].unique()), colnames] = \
        subset_selected.loc[~subset_selected['Condition'].isin(stats_df['Control'].unique()), colnames].shift(axis = 1, periods = boxplot_shift_var.get()*3)

    # Exclude specific stages
    identifiers = subset_selected.columns.str.replace('L','').str.replace('I','').str.replace('M','')
    molt_selection = list([True])+list(~(identifiers[1:].astype(int)>molts_to_plot))
    subset_selected = subset_selected.loc[:,molt_selection]
    subset_selected = subset_selected.melt(id_vars = 'Condition', var_name = 'State', value_name = 'Period')
    # stats_df_s = stats_df[subset_selected['State'].unique()]
    # stats_df_s = stats_df_s.loc[:,molt_selection[1:]]
    
    # Create each plot
    if boxplot_set_group == 'State':
        sorting_array = state_def
    elif boxplot_set_group == 'Stage':
        sorting_array = stage_def

    for sort_sel in sorting_array:
        # Create subset
        subset_state = subset_selected.loc[subset_selected['State'].str.contains(sort_sel)]
        
        # Create window
        window_boxplot_plot = tk.Toplevel(window_GUI)
        window_boxplot_plot.configure(bg = '#F9F9F9')
        window_boxplot_plot.title('Graph on ' + sort_sel)
        
        # Create a button to save
        wset_molts_button = tk.Button(master = window_boxplot_plot,
                                command = save_boxplot,
                                height = 1,
                                width = 10,
                                pady = 5,
                                padx = 5,
                                text = "Save boxplot")
        
        # Plotting params
        boxplot_params = {
            'data': subset_state,
            'x': 'State',
            'y': 'Period',
            'hue': 'Condition',
            'hue_order': conditions_selected,
            'linewidth': boxplot_linewidth,
            'fliersize':boxplot_markersize
            }
        
        # Create figure
        fig_boxplot = plt.figure(figsize = (7, 3), dpi = 200)
        boxplot_subplot = fig_boxplot.add_subplot(111)
        
        # Annotation  [(JDW408, M1) ,(LucIV, M1)] # The other way around
        # Annotation  [(M1, JDW408) ,(M1, LucIV)] 
        if (boxplot_stats_var.get() == 1):
            # Define pairs
            pairs = stats_df[stats_df['Sample'] != stats_df['Control']][['Sample','Control']]
            pairs = pairs[pairs.isin(conditions_selected).mean(axis = 1)==1]
            pairs[subset_state['State'].unique()] = 0
            pairs = pairs.melt(id_vars = ['Sample','Control'])
            
            
            stat_pairs = [[(pairs.loc[k,'variable'], pairs.loc[k,'Sample']),
                            (pairs.loc[k,'variable'], pairs.loc[k,'Control'])]
                            for k in range(0,pairs.shape[0])]


            
            # print(stat_pairs)
                    
            with sns.plotting_context('notebook', font_scale = .5):
            
                # Plot with seaborn
                if boxplot_selection_var.get() == 'Box':
                    boxplot_subplot = sns.boxplot(ax = boxplot_subplot, **boxplot_params)
                elif boxplot_selection_var.get() == 'Violin':
                    boxplot_subplot = sns.violinplot(ax = boxplot_subplot, **boxplot_params)
                elif boxplot_selection_var.get() == 'Swarm':
                    del boxplot_params['fliersize']
                    boxplot_params['dodge'] = True
                    boxplot_params['size'] = 1.5
                    boxplot_subplot = sns.swarmplot(ax = boxplot_subplot, **boxplot_params)
                elif boxplot_selection_var.get() == 'Strip':
                    del boxplot_params['fliersize']
                    boxplot_params['dodge'] = True
                    boxplot_params['size'] = 1.5
                    boxplot_subplot = sns.stripplot(ax = boxplot_subplot, **boxplot_params)
                elif boxplot_selection_var.get() == 'Bx+Sw':
                    boxplot_subplot = sns.boxplot(ax = boxplot_subplot, **boxplot_params)
                    del boxplot_params['fliersize']
                    boxplot_params['dodge'] = True
                    boxplot_params['size'] = 1
                    boxplot_subplot = sns.swarmplot(ax = boxplot_subplot, **boxplot_params)
                elif boxplot_selection_var.get() == 'Vl+Sw':
                    boxplot_subplot = sns.violinplot(ax = boxplot_subplot, **boxplot_params)
                    del boxplot_params['fliersize']
                    boxplot_params['dodge'] = True
                    boxplot_params['size'] = 1
                    boxplot_subplot = sns.swarmplot(ax = boxplot_subplot, **boxplot_params)
                elif boxplot_selection_var.get() == 'Bx+St':
                    boxplot_subplot = sns.boxplot(ax = boxplot_subplot, **boxplot_params)
                    del boxplot_params['fliersize']
                    boxplot_params['dodge'] = True
                    boxplot_params['size'] = 1
                    boxplot_subplot = sns.stripplot(ax = boxplot_subplot, **boxplot_params)
                elif boxplot_selection_var.get() == 'Vl+St':
                    boxplot_subplot = sns.violinplot(ax = boxplot_subplot, **boxplot_params)
                    del boxplot_params['fliersize']
                    boxplot_params['dodge'] = True
                    boxplot_params['size'] = 1
                    boxplot_subplot = sns.stripplot(ax = boxplot_subplot, **boxplot_params)
                    
                if boxplot_set_0:
                    fig_boxplot.gca().set_ylim(bottom=0)
            
                # Add annotations
                annotator = Annotator(boxplot_subplot, stat_pairs, **boxplot_params)
                annotator.configure(test='Mann-Whitney', verbose = False).apply_and_annotate()
                boxplot_subplot.legend(bbox_to_anchor=(1.02, 1), loc='upper left', borderaxespad=0)

        else:
            if boxplot_selection_var.get() == 'Box':
                boxplot_subplot = sns.boxplot(ax = boxplot_subplot, **boxplot_params)
            elif boxplot_selection_var.get() == 'Violin':
                boxplot_subplot = sns.violinplot(ax = boxplot_subplot, **boxplot_params)
            elif boxplot_selection_var.get() == 'Swarm':
                del boxplot_params['fliersize']
                boxplot_params['dodge'] = True
                boxplot_params['size'] = 1.5
                boxplot_subplot = sns.swarmplot(ax = boxplot_subplot, **boxplot_params)
            elif boxplot_selection_var.get() == 'Strip':
                del boxplot_params['fliersize']
                boxplot_params['dodge'] = True
                boxplot_params['size'] = 1.5
                boxplot_subplot = sns.stripplot(ax = boxplot_subplot, **boxplot_params)
            elif boxplot_selection_var.get() == 'Bx+Sw':
                boxplot_subplot = sns.boxplot(ax = boxplot_subplot, **boxplot_params)
                del boxplot_params['fliersize']
                boxplot_params['dodge'] = True
                boxplot_params['size'] = 1
                boxplot_subplot = sns.swarmplot(ax = boxplot_subplot, **boxplot_params)
            elif boxplot_selection_var.get() == 'Vl+Sw':
                boxplot_subplot = sns.violinplot(ax = boxplot_subplot, **boxplot_params)
                del boxplot_params['fliersize']
                boxplot_params['dodge'] = True
                boxplot_params['size'] = 1
                boxplot_subplot = sns.swarmplot(ax = boxplot_subplot, **boxplot_params)
            elif boxplot_selection_var.get() == 'Bx+St':
                boxplot_subplot = sns.boxplot(ax = boxplot_subplot, **boxplot_params)
                del boxplot_params['fliersize']
                boxplot_params['dodge'] = True
                boxplot_params['size'] = 1
                boxplot_subplot = sns.stripplot(ax = boxplot_subplot, **boxplot_params)
            elif boxplot_selection_var.get() == 'Vl+St':
                boxplot_subplot = sns.violinplot(ax = boxplot_subplot, **boxplot_params)
                del boxplot_params['fliersize']
                boxplot_params['dodge'] = True
                boxplot_params['size'] = 1
                boxplot_subplot = sns.stripplot(ax = boxplot_subplot, **boxplot_params)
                
            boxplot_subplot.legend(bbox_to_anchor=(1.02, 1), loc='upper left', borderaxespad=0)
            if boxplot_set_0:
                fig_boxplot.gca().set_ylim(bottom=0)

        fig_boxplot.tight_layout()
        
        if boxplot_autosave_var.get()==1:
            if boxplot_selection_var.get() == 'Box':
               plot_type = 'Boxplot_'
            elif boxplot_selection_var.get() == 'Violin':
                plot_type = 'Violinplot_'
            elif boxplot_selection_var.get() == 'Swarm':
                plot_type = 'Swarmplot_'
            elif boxplot_selection_var.get() == 'Strip':
                plot_type = 'Stripplot_'
            elif boxplot_selection_var.get() == 'Bx+Sw':
                plot_type = 'Boxplot_with_data_'
            elif boxplot_selection_var.get() == 'Vl+Sw':
                plot_type = 'Violinplot_with_data_'
            elif boxplot_selection_var.get() == 'Bx+St':
                plot_type = 'Boxplot_with_data_'
            elif boxplot_selection_var.get() == 'Vl+St':
                plot_type = 'Violinplot_with_data_'
            
            if boxplot_shift_var.get() != 0:
                plot_type += '_Shifted'+ str(boxplot_shift_var.get())+'_'
                
            fig_boxplot.savefig(os.path.join(main_dir, boxplot_folder, plot_type+
                                             str(sort_sel) + '_Auto_'+
                                             str(datetime.now()).split('.')[0].replace('-', '_').replace(':', '_').replace(' ', '__')+
                                             exporting_extension), dpi = 300)
                
        # Embed
        canvas = tkagg.FigureCanvasTkAgg(fig_boxplot,
                                master = window_boxplot_plot)  
        canvas.draw()
        plt.close()
        
        
        # placing the canvas on the Tkinter window
        canvas.get_tk_widget().grid(row = 0, column = 0, 
                                    padx=10, pady = 5)
        
        # # creating the Matplotlib toolbar
        # toolbar = tkagg.NavigationToolbar2Tk(canvas,
        #                                      window_boxplot_plot)
        # toolbar.update()
        
        # canvas.get_tk_widget().grid(row = 0, column = 0, 
        #                             padx=10, pady = 5)
        
        wset_molts_button.grid(column = 0, row = 2, sticky = tk.SE)
        
    return

def generate_pairplot():
    global info_df, conditions_selected, state_sel, fig_boxplot, \
        boxplot_autosave_var, boxplot_folder, stats_df, summary_df,\
        pairplot_stats_var, pairplot_plot_on_var, pairplot_regression_var,\
        exporting_extension, stages_pairplot_sel, pairplot_logistic_var,\
        pairplot_outliers_var, pairplot_sameplot_var
    
    # Compute molt_metrics
    compute_molt_metrics()
    
    # plot only valid
    valid_df = info_df.loc[info_df['is_valid']==1]
    
    # Defining what to plot
    if pairplot_plot_on_var.get() == 'Times':
        subset_sel = valid_df.iloc[:,3:2*n_molts+4]
    elif  pairplot_plot_on_var.get() == 'Durations':
        subset_sel = valid_df.iloc[:,2*n_molts+4:]
    elif pairplot_plot_on_var.get() == 'Custom':
        if 'stages_pairplot_sel' not in globals():
            subset_sel = valid_df.iloc[:,3:5]
        else:
            subset_sel = valid_df[stages_pairplot_sel]
                
        
    # condition_sel = conditions_unique[0]
    # info_df_set = valid_df.loc[valid_df['Condition'] == condition_sel]
    
    
    # sns.pairplot(info_df_set.iloc[:,3:2*n_molts+4], kind="reg")
    # plt.suptitle(condition_sel)
    if pairplot_sameplot_var.get() == 0:
        for condition_sel in conditions_selected:
            print('Plotting ' + condition_sel)
            # Create subset
            subset_state = subset_sel.loc[valid_df['Condition'] == condition_sel]
            
            if pairplot_outliers_var.get()==1:
                # Remove outleis
                IQR = subset_state.quantile(.75)-subset_state.quantile(.25)
                l_out = (subset_state.quantile(.25) - 3 * IQR)
                u_out = (subset_state.quantile(.75) + 3 * IQR)
                subset_state = subset_state[(subset_state>=l_out)&(subset_state<=u_out)]
            
            
            if pairplot_logistic_var.get()==1:
                subset_state = (subset_state-subset_state.min(0))/\
                               (subset_state.max(0)-subset_state.min(0))
            
            # Create window
            window_pairplot_plot = tk.Toplevel(window_GUI)
            window_pairplot_plot.configure(bg = '#F9F9F9')
            window_pairplot_plot.title('Pairplots of '+pairplot_plot_on_var.get())
            
            # Create a button to save
            wset_molts_button = tk.Button(master = window_pairplot_plot,
                                    command = save_boxplot,
                                    height = 1,
                                    width = 10,
                                    pady = 5,
                                    padx = 5,
                                    text = "Save Pairplot")
            
            def corrfunc(x, y, hue=None, ax=None, **kws):
                nans = (np.isnan(x))|(np.isnan(y))
                if (~nans).sum()>1:
                    r, _ = stats.pearsonr(x[~nans], y[~nans])
                else:
                    r = np.nan
                ax = ax or plt.gca()
                ax.annotate(f'r = {r:.2f}', xy=(.15, .7), fontsize = 8,
                            xycoords=ax.transAxes)
            # with sns.set(font_scale = 1.2, style = 'white'):
        
            # Create figure
            # fig_pairplot = plt.figure(figsize = (4, 4),
            #   dpi = 200)
            # pairplot_subplot = fig_pairplot.add_subplot(111)
            # pairplot_subplot = gridspec.GridSpec(1, 1)
            
            # sns.set_style("whitegrid")
            # sns.set(font_scale = 1.2, style='whitegrid')
            pairgrid_main = sns.PairGrid(subset_state)
            
            pairgrid_main.fig.suptitle(condition_sel, size=12)
            pairgrid_main.fig.subplots_adjust(top=.89)
            
            pairgrid_main.map_diag(sns.histplot)
            
            if pairplot_regression_var.get():
                pairgrid_main.map_lower(sns.regplot, logistic = bool(pairplot_logistic_var.get()), 
                                        scatter_kws={'s':1},
                                        line_kws={'linewidth':.5})
            else:
                pairgrid_main.map_lower(sns.scatterplot, s=3)
                
                
            pairgrid_main.map_upper(corrfunc)
            
            pairgrid_main.fig.set_figwidth(subset_sel.shape[1]+1)
            pairgrid_main.fig.set_figheight(subset_sel.shape[1])
            pairgrid_main.fig.set_dpi(100)
            # pairgrid_main.fig.set_tight_layout()
            plt.tight_layout()
    
            fig_pairplot = pairgrid_main.fig
    
        
        
            if boxplot_autosave_var.get()==1:
                fig_pairplot.savefig(os.path.join(main_dir, boxplot_folder, 'Pairplot_'+
                                                 condition_sel + '_Auto_' + 
                                                 pairplot_plot_on_var.get() + '_Logistic_' + 
                                                 str(bool(pairplot_logistic_var.get()))+ '_Outliers_' + 
                                                 str(bool(pairplot_outliers_var.get()))+ '_'+
                                                 str(datetime.now()).split('.')[0].replace('-', '_').replace(':', '_').replace(' ', '__')+
                                                 exporting_extension), 
                                                 dpi = 500)
                
        # Embed
        canvas = tkagg.FigureCanvasTkAgg(fig_pairplot,
                                master = window_pairplot_plot)  
        canvas.draw()
        plt.close()
    
    
        # placing the canvas on the Tkinter window
        canvas.get_tk_widget().grid(row = 0, column = 0, 
                                    padx=10, pady = 5)
    
        
        # # creating the Matplotlib toolbar
        # toolbar = tkagg.NavigationToolbar2Tk(canvas,
        #                                      window_boxplot_plot)
        # toolbar.update()
        
        # canvas.get_tk_widget().grid(row = 0, column = 0, 
        #                             padx=10, pady = 5)
        
        wset_molts_button.grid(column = 0, row = 3, sticky = tk.SE)
                
    else:
        # Create subset
        subset_state = subset_sel.loc[valid_df['Condition'].isin(conditions_selected)]
        
        if pairplot_outliers_var.get()==1:
            # Remove outleis
            IQR = subset_state.quantile(.75)-subset_state.quantile(.25)
            l_out = (subset_state.quantile(.25) - 3 * IQR)
            u_out = (subset_state.quantile(.75) + 3 * IQR)
            subset_state = subset_state[(subset_state>=l_out)&(subset_state<=u_out)]
        
        
        if pairplot_logistic_var.get()==1:
            subset_state = (subset_state-subset_state.min(0))/\
                           (subset_state.max(0)-subset_state.min(0))
                    
        # add conditions
        subset_state['Condition'] = valid_df.loc[valid_df['Condition'].isin(conditions_selected), 'Condition']

        # Create window
        window_pairplot_plot = tk.Toplevel(window_GUI)
        window_pairplot_plot.configure(bg = '#F9F9F9')
        window_pairplot_plot.title('Pairplots of '+pairplot_plot_on_var.get())
        
        # Create a button to save
        wset_molts_button = tk.Button(master = window_pairplot_plot,
                                command = save_boxplot,
                                height = 1,
                                width = 10,
                                pady = 5,
                                padx = 5,
                                text = "Save Pairplot")
        
        def corrfunc(x, y, hue=None, ax=None, **kws):
            for k_sel, hue_sel in enumerate(hue.unique()):
                x_subset = x[hue==hue_sel]
                y_subset = y[hue==hue_sel]
                nans = (np.isnan(x_subset))|(np.isnan(y_subset))
                if (~nans).sum()>1:
                    r, _ = stats.pearsonr(x_subset[~nans], y_subset[~nans])
                else:
                    r = np.nan
                ax = ax or plt.gca()
                ax.annotate(f'.', xy=(.05, .72-k_sel*.2), fontsize = 24, color = plt_colours[k_sel],
                            xycoords=ax.transAxes)
                ax.annotate(f'r = {r:.2f}', xy=(.2, .7-k_sel*.2), fontsize = 8,
                            xycoords=ax.transAxes)
        # with sns.set(font_scale = 1.2, style = 'white'):
    
        # Create figure
        # fig_pairplot = plt.figure(figsize = (4, 4),
        #   dpi = 200)
        # pairplot_subplot = fig_pairplot.add_subplot(111)
        # pairplot_subplot = gridspec.GridSpec(1, 1)
        
        # sns.set_style("whitegrid")
        # sns.set(font_scale = 1.2, style='whitegrid')
        pairgrid_main = sns.PairGrid(subset_state, hue = 'Condition')
        
        pairgrid_main.fig.suptitle(conditions_selected[0]+' Together', size=12)
        # pairgrid_main.fig.subplots_adjust(top=.89)
        
        pairgrid_main.map_diag(sns.histplot)
        
        if pairplot_regression_var.get():
            pairgrid_main.map_lower(sns.regplot, logistic = bool(pairplot_logistic_var.get()), 
                                    scatter_kws={'s':1},
                                    line_kws={'linewidth':.5})
        else:
            pairgrid_main.map_lower(sns.scatterplot, s=3)
            
            
        pairgrid_main.map_upper(corrfunc)
        pairgrid_main.add_legend()
        # pairgrid_main.add_legend(bbox_to_anchor=(1.01, .5), loc='lower left', borderaxespad=0)
        # pairgrid_main.fig.legend(bbox_to_anchor=(1.01, .5), loc='lower left', borderaxespad=0)
        # pairgrid_main.fig.subplots_adjust(right=0.7)
        pairgrid_main.fig.set_figwidth(subset_sel.shape[1]+1)
        pairgrid_main.fig.set_figheight(subset_sel.shape[1])
        pairgrid_main.fig.set_dpi(100)
        
        # pairgrid_main.fig.tight_layout(renderer = None)
        plt.tight_layout(rect=[0.025, 0.025, .9-.25/(subset_sel.shape[1]-1), .95])

        fig_pairplot = pairgrid_main.fig

    
    
        if boxplot_autosave_var.get()==1:
            fig_pairplot.savefig(os.path.join(main_dir, boxplot_folder, 'Pairplot_'+
                                             conditions_selected[0] + 'Together_Auto_' + 
                                             pairplot_plot_on_var.get() + '_Logistic_' + 
                                             str(bool(pairplot_logistic_var.get()))+ '_Outliers_' + 
                                             str(bool(pairplot_outliers_var.get()))+ '_'+
                                             str(datetime.now()).split('.')[0].replace('-', '_').replace(':', '_').replace(' ', '__')+
                                             exporting_extension), 
                                             dpi = 500)
                
        # Embed
        canvas = tkagg.FigureCanvasTkAgg(fig_pairplot,
                                master = window_pairplot_plot)  
        canvas.draw()
        plt.close()
    
    
        # placing the canvas on the Tkinter window
        canvas.get_tk_widget().grid(row = 0, column = 0, 
                                    padx=10, pady = 5)
    
        
        # # creating the Matplotlib toolbar
        # toolbar = tkagg.NavigationToolbar2Tk(canvas,
        #                                      window_boxplot_plot)
        # toolbar.update()
        
        # canvas.get_tk_widget().grid(row = 0, column = 0, 
        #                             padx=10, pady = 5)
        
        wset_molts_button.grid(column = 0, row = 3, sticky = tk.SE)
        
    return

# Auxin tools
def auxin_tools():
    global info_df, xlim_heatmap, vheatmap, xlim0_entry, xlim1_entry,\
        vlim0_entry, vlim1_entry, colormap, parula_map, colormaps_var,\
        plot_reduced_sample, plot_reduced_var, addition_time,\
        plot_addition, plot_addition_time_var, alignment_state, alignment_state_var, \
        exporting_extension, image_formats_var, image_formats, condition_sel_var,\
        event_state_var, auxin_time_th, treshold_selection, selected_label_var,\
        highlight_var, predicted_selection, predicted_label_var

    
    # Create window
    auxing_tools_plot = tk.Toplevel(window_GUI)
    auxing_tools_plot.configure(bg = '#F9F9F9')
    auxing_tools_plot.title('Auxin tools')
    
    # Redefining custom limit by default
    xlim_heatmap[1] = measure_detrend_df.columns[-1]*sampling_frequency/time_unit_conversion
    
    condition_sel_var = tk.StringVar(master = window_GUI)
    condition_sel_var.set('Empty')
    
    # Find event of interest
    event_arg = info_df.isna().sum().diff().argmax()
    if event_arg < 2: event_arg = 2
    
    # Setting alignment
    event_state_var = tk.StringVar(master = auxing_tools_plot)
    event_state_var.set(info_df.columns[event_arg])
    
    #
    
    def set_event_state(choice):
        global event_state_var, larval_states
        alignment_state = event_state_var.get()
        event_state_var.set(alignment_state)
        # state_number = invalid_var_options.index(choice)
    
    event_state_label = tk.Label(master = auxing_tools_plot,
                            text = 'Select event',
                            bg = '#F9F9F9')
    event_state_menu = tk.OptionMenu(auxing_tools_plot, 
                                event_state_var, 
                                *larval_states,
                                command = set_event_state)
    
    def heatmap_select():
        info_df_hm = info_df.copy()
        measure_detrend_df_hm = measure_detrend_df.copy()
        if hatch_alignment: info_df_hm.iloc[:,3:] = (info_df_hm.iloc[:,3:].T - info_df_hm.iloc[:,3]).T
        
        # condition_sel = info_df_hm['Condition'].unique()[0]
        condition_sums = info_df.groupby('Condition').sum()
        condition_sums = condition_sums[condition_sums['is_valid']!=0]
        
        if condition_sel_var.get() == 'Empty':
            condition_sel = condition_sums[condition_sums['is_valid'] == condition_sums['is_valid'].min()].index[0]
        else:
            condition_sel = condition_sel_var.get()
            
        condition_sel_var.set(condition_sel)
    
        # Create subplot
        measure_condition = measure_detrend_df_hm.loc[info_df_hm['Condition'] == condition_sel]
        info_condition = info_df.loc[info_df['Condition'] == condition_sel]
        info_condition_hm = info_df_hm.loc[info_df_hm['Condition'] == condition_sel]
        
        # Remove not valid
        measure_condition = measure_condition.loc[info_condition['is_valid'] == 1]
        info_condition = info_condition.loc[info_condition['is_valid'] == 1]
        info_condition_hm = info_condition_hm.loc[info_condition_hm['is_valid'] == 1]
        
        # Aligment
        event_arg = info_df.columns.get_loc(event_state_var.get())
        # state_sort = info_condition_hm[alignment_state].argsort().argsort().argsort()
        state_sort = info_condition_hm[info_df.columns[event_arg-1:event_arg+1]].sort_values(by = list(info_df.columns[event_arg-1:event_arg+1][::-1])).index
        measure_sort = measure_condition.loc[state_sort]
        # measure_sort.columns = np.round((measure_sort.columns/time_unit_conversion).astype(float),0)
        # measure_sort.columns = (measure_sort.columns/time_unit_conversion).astype(int)
        measure_sort.columns = np.round(measure_sort.columns/time_unit_conversion,0).astype(int)
    
        info_condition = info_condition.loc[state_sort]
        
        # Correct
        if hatch_alignment:
            heatmap_mat = np.zeros(measure_condition.shape)
        
            for k_hm in np.arange(0, heatmap_mat.shape[0]):
                arg_start = (measure_df.columns/time_unit_conversion<info_condition.iloc[k_hm,3]).sum()
                if arg_start == 0: 
                    heatmap_mat[k_hm,:] = measure_sort.iloc[k_hm,arg_start:]
                else:
                    heatmap_mat[k_hm,:-arg_start] = measure_sort.iloc[k_hm,arg_start:]
        else:
            heatmap_mat = measure_sort.values
                
        heatmap_mat = pd.DataFrame(data = heatmap_mat, 
                                   index = measure_sort.index,
                                   columns = measure_sort.columns)
        
        return heatmap_mat, measure_sort, condition_sums, state_sort, info_condition, condition_sel
    
    heatmap_mat, measure_sort, condition_sums, state_sort, info_condition, condition_sel = \
        heatmap_select()
        
    threshold_selection = (xlim_heatmap[1]/sampling_frequency - info_condition[event_state_var.get()])<auxin_time_th
    predicted_selection = []
    
    # Setting molts
    xlim_label = tk.Label(master = auxing_tools_plot,
                          text = 'Time limits',
                          bg = '#F9F9F9')
    
    xlim0_entry = tk.Entry(master = auxing_tools_plot, width = 8, 
                            justify='center')
    xlim0_entry.insert(tk.END, int(xlim_heatmap[0]/sampling_frequency))
    xlim1_entry = tk.Entry(master = auxing_tools_plot, width = 8, 
                            justify='center')
    xlim1_entry.insert(tk.END, int(xlim_heatmap[1]/sampling_frequency))
    
    vlim_label = tk.Label(master = auxing_tools_plot,
                          text = 'Scale limits',
                          bg = '#F9F9F9')
    
    vlim0_entry = tk.Entry(master = auxing_tools_plot, width = 8, 
                            justify='center')
    vlim0_entry.insert(tk.END, vheatmap[0])
    vlim1_entry = tk.Entry(master = auxing_tools_plot, width = 8, 
                            justify='center')
    vlim1_entry.insert(tk.END, vheatmap[1])
    
        
    # Setting threshold
    period_label = tk.Label(master = auxing_tools_plot,
                                text = 'Period selection',
                                bg = '#F9F9F9')
    period_backwards_entry = tk.Entry(master = auxing_tools_plot, width = 8, 
                            justify='center')
    period_backwards_entry.insert(tk.END, auxin_time_th)
    period_forward_entry = tk.Entry(master = auxing_tools_plot, width = 8, 
                            justify='center')
    period_forward_entry.insert(tk.END, 0)
    
    # Setting sample
    def set_condition_sel(choice):
        global info_df, condition_sel_var, condition_sel, condition_sums
        condition_sel = condition_sel_var.get()
        condition_sel_var.set(condition_sel)
        # state_number = invalid_var_options.index(choice)
        
    condition_sel_label = tk.Label(master = auxing_tools_plot,
                            text = 'Select condition',
                            bg = '#F9F9F9')
    condition_sel_var.set(condition_sel)
    condition_sel_menu = tk.OptionMenu(auxing_tools_plot, 
                                condition_sel_var, 
                                *list(condition_sums.index),
                                command = set_condition_sel)
    
    # Setting formats
    def set_image_formats(choice):
        global info_df, image_formats_var, image_formats, exporting_extension
        exporting_extension = image_formats_var.get()
        image_formats_var.set(exporting_extension)
        # state_number = invalid_var_options.index(choice)
        
    image_formats = ['.pdf', '.png', '.eps', '.jpg']
    image_formats_label = tk.Label(master = auxing_tools_plot,
                            text = 'Select image format',
                            bg = '#F9F9F9')
    image_formats_var = tk.StringVar(master = window_GUI)
    image_formats_var.set(exporting_extension)
    image_formats_menu = tk.OptionMenu(auxing_tools_plot, 
                                image_formats_var, 
                                *image_formats,
                                command = set_image_formats)
    
    def set_plot_reduced():
        global plot_reduced, plot_reduced_var
        plot_reduced = plot_reduced_var.get()
        
    plot_reduced_var = tk.IntVar(master = window_GUI)
    plot_reduced_var.set(0) 
    plot_reduced_check = tk.Checkbutton(master = auxing_tools_plot,
                                 text = 'Select key samples',
                                 variable = plot_reduced_var,
                                 bg = '#F9F9F9',
                                 onvalue = 1,
                                 offvalue = 0,
                                 width = 28,
                                 command = set_plot_reduced)
    
    def set_highlight_check():
        global highlight_samples, highlight_var
        highlight_samples = highlight_var.get()
        
    highlight_var = tk.IntVar(master = window_GUI)
    highlight_var.set(highlight_samples) 
    highlight_check = tk.Checkbutton(master = auxing_tools_plot,
                                 text = 'Highlight samples',
                                 variable = highlight_var,
                                 bg = '#F9F9F9',
                                 onvalue = 1,
                                 offvalue = 0,
                                 width = 28,
                                 command = set_highlight_check)
    
    # Showing current value and measure
    selected_label_var = tk.StringVar(master = auxing_tools_plot)
    selected_label_var.set(','.join(list(measure_sort[threshold_selection].index)))
    selected_label = tk.Label(master = auxing_tools_plot, 
                           textvariable = selected_label_var, 
                           bg = '#F9F9F9',
                           anchor="w",
                           width = 110)
    
    predicted_label_var = tk.StringVar(master = auxing_tools_plot)
    predicted_label_var.set(predicted_selection)
    predicted_label = tk.Label(master = auxing_tools_plot, 
                           textvariable = predicted_label_var, 
                           bg = '#F9F9F9',
                           anchor="w",
                           width = 110)
    
    def hmplot():
        global xlim0_entry, xlim1_entry, vlim0_entry, vlim1_entry, colormap, highlight_var,\
            threshold_selection, selected_label_var, predicted_selection, predicted_label_var,\
            plot_reduced_var
        heatmap_mat, measure_sort, condition_sums, state_sort, info_condition, condition_sel = \
            heatmap_select()
            
        xlim_heatmap = [float(xlim0_entry.get())*sampling_frequency, 
                        float(xlim1_entry.get())*sampling_frequency]
        vheatmap = [float(vlim0_entry.get()), float(vlim1_entry.get())]
        
        if highlight_var.get():
            # Backwards
            auxin_time_th = float(period_backwards_entry.get())
            threshold_selection = (xlim_heatmap[1]/sampling_frequency - info_condition[event_state_var.get()])<auxin_time_th
            selected_label_var.set(','.join(list(measure_sort[threshold_selection].index)))
            heatmap_mat[threshold_selection] += 1
            
            # Forward
            arg_sel = info_df.columns.get_loc(event_state_var.get())
            auxin_time_th_f = float(period_forward_entry.get())
            sub_mat = info_condition[info_condition.columns[arg_sel-1:arg_sel+1]]
            T_comp = sub_mat.diff(axis = 1).iloc[:,-1].mean()
            processed_sub = (xlim_heatmap[1]/sampling_frequency - (sub_mat.iloc[:,0] + T_comp))
            predicted_selection = (processed_sub<auxin_time_th_f)&(processed_sub>=0)
            predicted_selection = (~threshold_selection)&(predicted_selection)
            predicted_label_var.set(','.join(list(measure_sort[predicted_selection].index)))
            heatmap_mat[predicted_selection] += .7

        if plot_reduced_var.get():
            rang= 7
            vals = [info_condition.index.get_loc(x) for x in info_condition.loc[threshold_selection|predicted_selection,:].index]
            heatmap_mat = heatmap_mat.iloc[max(min(vals)-rang,0):min(max(vals)+rang,info_condition.shape[0]-1)]
        
        # Plotting
        fig = plt.figure(figsize = (4.5,3),dpi = 200)
        ax = fig.add_subplot(111)
        sns.heatmap(heatmap_mat, ax = ax, cmap = colormap,
                    vmax = vheatmap[0], vmin = vheatmap[1],
                    xticklabels = 10*sampling_frequency,
                    yticklabels = heatmap_mat.index)
        if (plot_addition) & ~np.isnan(addition_time):
            plt.axvline(addition_time*sampling_frequency, color = 'red')
        plt.xlabel('Time')
        plt.xlim([xlim_heatmap[0], xlim_heatmap[1]])
        plt.yticks(rotation = 0)
        plt.title('Condition: ' + condition_sel + ', n = ' + str(measure_sort.shape[0]))
        
        plt.tight_layout()
        

        # Create canvas
        canvas = tkagg.FigureCanvasTkAgg(fig, auxing_tools_plot)                
        canvas.get_tk_widget().grid(column = 0, row = 0, columnspan = 12, rowspan = 1)   
        
    hmplot()
        
    def generate_single_hm():
        global xlim0_entry, xlim1_entry, vlim0_entry, vlim1_entry, colormap, highlight_var,\
            threshold_selection, selected_label_var, predicted_selection, predicted_label_var,\
            plot_reduced_var
        heatmap_mat, measure_sort, condition_sums, state_sort, info_condition, condition_sel = \
            heatmap_select()
            
        xlim_heatmap = [float(xlim0_entry.get())*sampling_frequency, 
                        float(xlim1_entry.get())*sampling_frequency]
        vheatmap = [float(vlim0_entry.get()), float(vlim1_entry.get())]
        
        if highlight_var.get():
            # Backwards
            auxin_time_th = float(period_backwards_entry.get())
            threshold_selection = (xlim_heatmap[1]/sampling_frequency - info_condition[event_state_var.get()])<auxin_time_th
            selected_label_var.set(','.join(list(measure_sort[threshold_selection].index)))
            heatmap_mat[threshold_selection] += 1
            
            # Forward
            arg_sel = info_df.columns.get_loc(event_state_var.get())
            auxin_time_th_f = float(period_forward_entry.get())
            sub_mat = info_condition[info_condition.columns[arg_sel-1:arg_sel+1]]
            T_comp = sub_mat.diff(axis = 1).iloc[:,-1].mean()
            processed_sub = (xlim_heatmap[1]/sampling_frequency - (sub_mat.iloc[:,0] + T_comp))
            predicted_selection = (processed_sub<auxin_time_th_f)&(processed_sub>=0)
            predicted_selection = (~threshold_selection)&(predicted_selection)
            predicted_label_var.set(','.join(list(measure_sort[predicted_selection].index)))
            heatmap_mat[predicted_selection] += .7
            
        if plot_reduced_var.get():
            rang= 7
            vals = [info_condition.index.get_loc(x) for x in info_condition.loc[threshold_selection|predicted_selection,:].index]
            heatmap_mat = heatmap_mat.iloc[max(min(vals)-rang,0):min(max(vals)+rang,info_condition.shape[0]-1)]
        
        
        # Plotting
        fig = plt.figure(figsize = (4.5,3),dpi = 200)
        ax = fig.add_subplot(111)
        sns.heatmap(heatmap_mat, ax = ax, cmap = colormap,
                    vmax = vheatmap[0], vmin = vheatmap[1],
                    xticklabels = 10*sampling_frequency,
                    yticklabels = heatmap_mat.index)
        if (plot_addition) & ~np.isnan(addition_time):
            plt.axvline(addition_time*sampling_frequency, color = 'red')

        # Create canvas
        canvas = tkagg.FigureCanvasTkAgg(fig, auxing_tools_plot)                
        canvas.get_tk_widget().grid(column = 0, row = 0, columnspan = 12, rowspan = 1)   
        
        plt.xlabel('Time')
        plt.xlim(xlim_heatmap)
        plt.yticks(rotation = 0)
        plt.title('Condition: ' + condition_sel + ', n = ' + str(measure_sort.shape[0]))
        plt.savefig(os.path.join(main_dir, heatmap_folder, 'Heatmap_'+
                                 condition_sel + '_Alignment_'+
                                 alignment_state + '_Hatch_' +
                                 str(bool(hatch_alignment)) + exporting_extension), dpi = 300)
        plt.close()
        
    xlim0_entry.bind(keys_action[0], lambda event:hmplot())
    xlim1_entry.bind(keys_action[0], lambda event:hmplot())
    vlim0_entry.bind(keys_action[0], lambda event:hmplot())
    vlim1_entry.bind(keys_action[0], lambda event:hmplot())        
    period_backwards_entry.bind(keys_action[0], lambda event:hmplot())
    period_forward_entry.bind(keys_action[0], lambda event:hmplot())
    
    replot_button = tk.Button(master = auxing_tools_plot,
                        command = hmplot,
                        bg = '#CAEEC2', 
                        height = 2,
                        width = 20,
                        pady = 0,
                        padx = 2,
                        text = "Replot")
    
    generate_single_hm_button = tk.Button(master = auxing_tools_plot,
                        command = generate_single_hm,
                        bg = '#ADD8E6', 
                        height = 1,
                        width = 20,
                        pady = 0,
                        padx = 2,
                        text = "Generate heatmap")
    
    period_backwards_text = tk.Text(master = auxing_tools_plot, 
                        borderwidth=0,
                        width = 8,
                        bg = '#F9F9F9',
                        height=1)
    period_backwards_text.tag_configure("bold", font="calibri 11 bold")
    
    period_backwards_text.insert('end', 'Selected: ', 'bold') 
    
    period_forward_text = tk.Text(master = auxing_tools_plot, 
                        borderwidth=0,
                        width = 8,
                        bg = '#F9F9F9',
                        height=1)
    period_forward_text.tag_configure("bold", font="calibri 11 bold")
    
    period_forward_text.insert('end', 'Predicted:', 'bold') 
    
    period_label.grid(row = 1,column =4, columnspan = 2, sticky = tk.W)
    period_backwards_entry.grid(row = 2,column =4, padx = 2, sticky = tk.E)
    period_forward_entry.grid(row = 2,column =5, padx = 2, sticky = tk.W)
    
    condition_sel_menu.config(width = 14, anchor='w')
    condition_sel_label.grid(row = 1,column =2, columnspan = 2, sticky = tk.W)
    condition_sel_menu.grid(row = 2,column =2, columnspan = 2, sticky = tk.W)
    
    event_state_menu.config(width = 14, anchor='w')
    event_state_label.grid(row = 3,column =2, columnspan = 2, sticky = tk.W)
    event_state_menu.grid(row = 4,column =2, columnspan = 2, sticky = tk.W)
    
    image_formats_menu.config(width = 14, anchor='w')
    image_formats_label.grid(row = 3,column =4, columnspan = 2, sticky = tk.W)
    image_formats_menu.grid(row = 4,column =4, columnspan = 2, sticky = tk.W)
    
    highlight_check.grid(row = 2,column =6, columnspan = 2, sticky = tk.W)
    
    plot_reduced_check.grid(row = 3,column =6, columnspan = 2, 
                                      rowspan = 2, sticky = tk.W)
    
    xlim_label.grid(row = 1,column  =9, columnspan = 1)
    xlim0_entry.grid(row = 2,column =9, padx = 4, sticky = tk.E)
    xlim1_entry.grid(row = 2,column =10, padx = 4, sticky = tk.W)
    
    vlim_label.grid(row = 3,column  =9, columnspan = 1)
    vlim0_entry.grid(row = 4,column =9, padx = 4, sticky = tk.E)
    vlim1_entry.grid(row = 4,column =10, padx = 4, sticky = tk.W)
    
    replot_button.grid(row = 2,column =11, rowspan = 2, sticky= tk.W)
    generate_single_hm_button.grid(row = 4,column =11, rowspan = 1, pady = 3,sticky= tk.NW)  
    selected_label.grid(row = 5, column = 3, columnspan = 9, padx = 2, sticky= tk.W)
    predicted_label.grid(row = 6, column = 3, columnspan = 9, padx = 2, sticky= tk.W)
    period_backwards_text.grid(row = 5, column = 2, padx = 2, sticky= tk.W)
    period_forward_text.grid(row = 6, column = 2, padx = 2, sticky= tk.W)

# Save output file
def save_trace():
    global fig, main_dir, trace_folder, info_df, sample_sel, exporting_extension
    fig.savefig(os.path.join(main_dir, trace_folder, 'Trace_'+
                             info_df.iloc[sample_sel,0] + '_' +  
                             info_df.index[sample_sel] + '_pos' +
                             str(sample_sel+1) + '_' + 
                             plot_scale + exporting_extension), dpi = 300)

# Save output file
def save_boxplot():
    global fig_boxplot, main_dir, boxplot_folder, info_df, state_sel,\
            boxplot_filename, boxplot_num,exporting_extension
    boxplot_num = boxplot_num + 1
    boxplot_filename = os.path.join(main_dir, boxplot_folder, 'Boxplot_'+
                                    str(datetime.now()).split('.')[0].replace('-', '_').replace(':', '_').replace(' ', '__')+
                                    '_'+str(boxplot_num)+exporting_extension)
    fig_boxplot.savefig(boxplot_filename, dpi = 300)

# To do
def save_barplot():
    global fig_boxplot, main_dir, boxplot_folder, info_df, state_sel,\
            boxplot_filename, boxplot_num,exporting_extension
    boxplot_num = boxplot_num + 1
    boxplot_filename = os.path.join(main_dir, boxplot_folder, 'Barplot_'+
                                    str(datetime.now()).split('.')[0].replace('-', '_').replace(':', '_').replace(' ', '__')+
                                    '_'+str(boxplot_num)+exporting_extension)
    fig_boxplot.savefig(boxplot_filename, dpi = 300)
    

# Save annotation button            
def save_file_to_xlsx_button():
    global output_file, info_df, measure_df, annotation_file, metadata_df, \
           stats_df, summary_df, measure_detrend_df
    save_file_to_xlsx(output_file, info_df, measure_df)
    if 'stats_df' not in globals(): stats_df = []
    else: 
        if isinstance(stats_df, pd.DataFrame): 
            stats_df.to_excel(stats_file, sheet_name = 'stats_df')
    if 'summary_df' not in globals(): summary_df = []
    else:
        if isinstance(summary_df, pd.DataFrame): 
            summary_df.to_excel(summary_file, sheet_name = 'summary_df')
    save_annotation_to_xlsx(annotation_file, info_df, measure_df, measure_detrend_df, 
                            metadata_df, stats_df, summary_df)
    
def open_file():
    global basename, xlim_plot, measure_df, info_df, measure_detrend_df, \
        molt_names, larval_states, larval_periods, valid_samples, conditions_unique, \
        stats_file, output_file, sample_sel, main_dir, heatmap_folder, \
        trace_folder, boxplot_folder, backup_folder, state_menu, postbackup_file, \
        prebackup_file, xlim_plot_set, main_dir, measure_detrend_df, \
        stats_df, time_unit_conversion, annotation_file, metadata_df, measure_file,\
        n_molts, summary_file, sample_sel_0, addition_time, summary_df, autosave_var
        
    sample_sel = 0
    
    # Open dialog
    filetypes = (('Text files (.txt)', '*.txt'),
                 ('Annotation files (.xlsx)', '*.xlsx'),
                 ('MATLAB Reader files (.mat)', '*.mat'))
    filename = tk.filedialog.askopenfilenames(
                            title = 'Open Luciferase Raw Data',
                            initialdir = default_initialdir,
                            filetypes = filetypes)
    
    # Loading measure_df
    if filename[0][-3:] == 'mat':
        
        # Check for existing file
        if os.path.exists(filename[0][:-4]+'_annotation.xlsx') or os.path.exists(filename[0][:-4]+'_results.xlsx'):
            running_mat_reader = tk.messagebox.askyesno(title = 'Opening file',
                                        message = 'A results file already exists. Continuing will overwrite the current file and delete all new annotations. \n Do you want to continue?')
        else: 
            running_mat_reader = True
            
        # Do it if true
        if running_mat_reader: 
            measure_df, info_df, output_file, prebackup_file, postbackup_file,\
                heatmap_folder, trace_folder, boxplot_folder, backup_folder, stats_file,\
                main_dir, measure_detrend_df, molt_names, larval_states, larval_periods, \
                annotation_file, metadata_df, addition_time, summary_file = \
                    backwards_reader(filename)
            
            # Default parameters (Advanced settings)
            xlim_plot = [measure_df.columns[0], \
                         measure_df.columns[-1]]
            xlim_plot_set = xlim_plot.copy()
            
    elif filename[0][-4:] == 'xlsx':
        if filename[0][-15:-5] == 'annotation':
            # Read annotation file
            measure_df, info_df, output_file, prebackup_file, postbackup_file,\
            heatmap_folder, trace_folder, boxplot_folder, backup_folder, stats_file,\
            summary_file, main_dir, measure_detrend_df, molt_names, larval_states, \
            larval_periods, annotation_file, metadata_df, addition_time, summary_df,\
            stats_df, n_molts = \
                annotation_reader(filename, n_molts)   
                        
            # Default parameters (Advanced settings)
            xlim_plot = [measure_df.columns[0], \
                         measure_df.columns[-1]]
            xlim_plot_set = xlim_plot.copy()
            
        else:
            tk.messagebox.showerror(title='Wrong file', 
                                    message='No annotation file has been openned. \
                                        Please, open a file that ends with \'_annotation.xlsx\' \
                                        If no annotation files are available, please open the raw txt file.')
    
        
    elif filename[0][-3:] == 'TXT':
        measure_df, position_file, output_file, prebackup_file, postbackup_file,\
            heatmap_folder, trace_folder, boxplot_folder, backup_folder, stats_file,\
            summary_file, main_dir, annotation_file, measure_file, addition_time = \
                dataset_loading(filename)

            
        # Default parameters (Advanced settings)
        xlim_plot = [measure_df.columns[0], measure_df.columns[-1]]
        xlim_plot_set = xlim_plot.copy()
        
        # Defining molts
        molt_names, larval_states, larval_periods = states_array(n_molts)
        
        # Generating the info_df function
        measure_df, info_df = info_df_loading(measure_df, output_file, position_file, 
                                              larval_states, default_molt_detection, 
                                              default_valid_detection, n_molts)
        
        # Gather metadata
        metadata_df = gather_metadata(measure_file, time_unit_conversion, n_molts, addition_time)
                
        # Set n_molts
        n_molts = int(max(re.findall(r'\d+',''.join(list(info_df.columns)))))
        molt_names, larval_states, larval_periods = states_array(n_molts)

        # Load stats
        if os.path.exists(stats_file): stats_df = pd.read_excel(stats_file, header = 0, index_col = 0) 
        
    # Create preliminary backup file
    info_df.to_excel(prebackup_file)
    
    # Fixing issues with labelling
    info_df['Condition'] = info_df['Condition'].str.replace(':','_')
    
    # Fixing issues with mac not considering negative values in excel
    info_df.loc[info_df['is_valid']>5,'is_valid'] = info_df.loc[info_df['is_valid']>5,'is_valid']-256
    
    # Details
    valid_samples = (info_df['is_valid']==1).astype(int).sum()
    conditions_unique = info_df['Condition'].unique()
    
    # Load data
    if info_df[info_df['Highlight'] > 1].shape[0]>0: 
        sample_sel = info_df.index.get_loc(info_df[info_df['Highlight'] > 1].index[0])
        sample_sel_0 = sample_sel
    
    # Computing the detrended data
    if not 'measure_detrend_df' in globals():
        measure_detrend_df =  measure_df.rolling(5,  center = True, min_periods = 1, axis = 1).median() /\
                              measure_df.rolling(73, center = True, min_periods = 1, axis = 1).mean()
    
    create_fig(sample_sel) 
    plot_annotation(sample_sel)
    restart_state()
    sample_sel_entry.delete(0, tk.END)
    sample_sel_entry.insert(tk.END, sample_sel+1)
    position_sel_entry.delete(0, tk.END)
    position_sel_entry.insert(tk.END, info_df.index[sample_sel])
    
    # Set autosave
    autosave_var.set(default_autosave) 

    
    # Allow for stats if controls have been defined
    if ('stats_df' in globals()):
        if (len(stats_df) > 0): 
            button_statistics.config(state='normal')

    # Restart Dropdown
    state_menu.destroy()
    state_menu = tk.OptionMenu(window_GUI, 
                            state_var, 
                            *larval_states,
                            command = set_state)
    state_menu.config(width = 15)
    state_menu.grid(row = 25, column = 3, columnspan = 2, rowspan = 2)
    state_menu.config(bg = plt_colours[(state_number+1)//2-1])
    
    return





### TOP WINDOW: SETTINGS WINDOW
def open_settings():
    global n_molts, wset_molts_entry, window_GUI, wset_hatch_alignment_var,\
        wset_default_molt_detection_var, wset_default_valid_detection_var,\
        wset_continue_deleting_var, image_formats_var, exporting_extension,\
        wset_set_hatch_to_zero_var, set_hatch_to_zero, larval_states,\
        alignment_state_var, alignment_state, wset_control_entry,\
        wset_hatch_alignment_check, addition_time, wset_auxin_entry

        
    # Creating window
    window_settings = tk.Toplevel(window_GUI)
    window_settings.configure(bg = '#F9F9F9')
    window_settings.title("Advanced settings")
    
    # Setting molts
    wset_molts_label = tk.Label(master = window_settings,
                                text = 'Max number of molts',
                                bg = '#F9F9F9')
    wset_molts_entry = tk.Entry(master = window_settings, width = 4, 
                            justify='center')
    wset_molts_entry.insert(tk.END, n_molts)
    wset_molts_entry.bind(keys_action[0], lambda event:set_n_molts())

    wset_molts_button = tk.Button(master = window_settings,
                        command = set_n_molts,
                        height = 1,
                        width = 5,
                        pady = 0,
                        padx = 2,
                        text = "Set")
    
    wset_molts_label.grid(row = 0,column =0, columnspan = 2, sticky = tk.E)
    wset_molts_entry.grid(row = 0,column =2)
    wset_molts_button.grid(row = 0,column =3, sticky = tk.W)
        
    # Automatic Molt detection
    wset_default_molt_detection_label = tk.Label(master = window_settings,
                            text = 'Automatic molt detection',
                            bg = '#F9F9F9')
    wset_default_molt_detection_var = tk.IntVar(master = window_GUI)
    wset_default_molt_detection_var.set(default_molt_detection) 
    wset_default_molt_detection_check = tk.Checkbutton(master = window_settings,
                                 text = ' ',
                                 variable = wset_default_molt_detection_var,
                                 bg = '#F9F9F9',
                                 onvalue = 1,
                                 offvalue = 0,
                                 command = set_default_molt_detection)
    wset_default_molt_detection_label.grid(row = 3,column =0, columnspan = 2, sticky = tk.E)
    wset_default_molt_detection_check.grid(row = 3,column =2, columnspan = 2, sticky = tk.W)
    
    # Automatic valid detection
    wset_default_valid_detection_label = tk.Label(master = window_settings,
                            text = 'Automatic valid detection',
                            bg = '#F9F9F9')
    wset_default_valid_detection_var = tk.IntVar(master = window_GUI)
    wset_default_valid_detection_var.set(default_valid_detection) 
    wset_default_valid_detection_check = tk.Checkbutton(master = window_settings,
                                 text = ' ',
                                 variable = wset_default_valid_detection_var,
                                 bg = '#F9F9F9',
                                 onvalue = 1,
                                 offvalue = 0,
                                 command = set_default_valid_detection)
    wset_default_valid_detection_label.grid(row = 4,column =0, columnspan = 2, sticky = tk.E)
    wset_default_valid_detection_check.grid(row = 4,column =2, columnspan = 2, sticky = tk.W)
    
    # Continuing deleting
    wset_continue_deleting_label = tk.Label(master = window_settings,
                            text = 'Advance state after clear',
                            bg = '#F9F9F9')
    wset_continue_deleting_var = tk.IntVar(master = window_GUI)
    wset_continue_deleting_var.set(continue_deleting) 
    wset_continue_deleting_check = tk.Checkbutton(master = window_settings,
                                 text = ' ',
                                 variable = wset_continue_deleting_var,
                                 bg = '#F9F9F9',
                                 onvalue = 1,
                                 offvalue = 0,
                                 command = set_continue_deleting)
    wset_continue_deleting_label.grid(row = 5,column =0, columnspan = 2, sticky = tk.E)
    wset_continue_deleting_check.grid(row = 5,column =2, columnspan = 2, sticky = tk.W)
    
    # Setting hatch to zero
    wset_set_hatch_to_zero_label = tk.Label(master = window_settings,
                            text = 'Set hatch to zero',
                            bg = '#F9F9F9')
    wset_set_hatch_to_zero_var = tk.IntVar(master = window_GUI)
    wset_set_hatch_to_zero_var.set(set_hatch_to_zero) 
    wset_set_hatch_to_zero_check = tk.Checkbutton(master = window_settings,
                                 text = ' ',
                                 variable = wset_set_hatch_to_zero_var,
                                 bg = '#F9F9F9',
                                 onvalue = 1,
                                 offvalue = 0,
                                 command = set_set_hatch_to_zero)
    wset_set_hatch_to_zero_label.grid(row = 6,column =0, columnspan = 2, sticky = tk.E)
    wset_set_hatch_to_zero_check.grid(row = 6,column =2, columnspan = 2, sticky = tk.W)
    
    
    # Align on hatch
    wset_hatch_alignment_label = tk.Label(master = window_settings,
                            text = 'Align on hatch',
                            bg = '#F9F9F9')
    wset_hatch_alignment_var = tk.IntVar(master = window_GUI)
    wset_hatch_alignment_var.set(hatch_alignment) 
    wset_hatch_alignment_check = tk.Checkbutton(master = window_settings,
                                 text = ' ',
                                 variable = wset_hatch_alignment_var,
                                 bg = '#F9F9F9',
                                 onvalue = 1,
                                 offvalue = 0,
                                 command = set_hatch_alignment)
    
    if wset_set_hatch_to_zero_var.get() == 1: wset_hatch_alignment_check.config(state='disabled',
                                                                 selectcolor = 'grey')
    else: wset_hatch_alignment_check.config(state=tk.NORMAL,
                                            selectcolor = 'white')
    
    
    wset_hatch_alignment_label.grid(row = 7,column =0, columnspan = 2, sticky = tk.E)
    wset_hatch_alignment_check.grid(row = 7,column =2, columnspan = 2, sticky = tk.W)
    
    # Setting auxin
    wset_auxin_label = tk.Label(master = window_settings,
                                text = 'Auxin addition',
                                bg = '#F9F9F9')
    wset_auxin_entry = tk.Entry(master = window_settings, width = 4, 
                            justify='center')
    wset_auxin_entry.insert(tk.END, addition_time)
    wset_auxin_entry.bind(keys_action[0], lambda event:set_auxin())

    wset_auxin_button = tk.Button(master = window_settings,
                        command = set_auxin,
                        height = 1,
                        width = 5,
                        pady = 0,
                        padx = 2,
                        text = "Set")
    
    wset_auxin_label.grid(row = 8,column =0, columnspan = 2, sticky = tk.E)
    wset_auxin_entry.grid(row = 8,column =2)
    wset_auxin_button.grid(row = 8,column =3, sticky = tk.W)
    
    return

def set_n_molts():
    global n_molts, wset_molts_entry, molt_names, larval_states, larval_periods,\
           info_df, state_menu, metadata_df
           
    if int(wset_molts_entry.get()) < n_molts:
        answer = tk.messagebox.askyesno(title = 'Setting number of molts',
                                        message = 'Do you want to reduce the maximum number of molts? \n This will remove columns (and their information).')
    else: 
        answer = True
        
    if answer:
        # Saving current molts
        n_molts_old = n_molts       
        n_molts = int(wset_molts_entry.get())
        # Creating array
        molt_names, larval_states, larval_periods = states_array(n_molts)
        # Redefine matrix
        info_df = info_df.iloc[:,:2*n_molts_old+4]
        # Reshape matrix
        if n_molts_old < n_molts:
            info_df = info_df.reindex(info_df.columns.union(larval_states, sort = False), axis = 1)
        elif n_molts_old > n_molts:
            info_df = info_df.iloc[:,:2*n_molts+4]
        # Restart Dropdown
        state_menu.destroy()
        state_menu = tk.OptionMenu(window_GUI, 
                                state_var, 
                                *larval_states,
                                command = set_state)
        state_menu.config(width = 15)
        state_menu.grid(row = 25, column = 3, columnspan = 2, rowspan = 2)
        
        # Save results
        metadata_df.loc['Number of molts'] = set_n_molts
    
def set_hatch_alignment():
    global hatch_alignment, wset_hatch_alignment_var
    hatch_alignment = wset_hatch_alignment_var.get()
    
def set_default_molt_detection():
    global default_molt_detection, wset_default_molt_detection_var
    default_molt_detection = wset_default_molt_detection_var.get()
    
def set_default_valid_detection():
    global default_valid_detection, wset_default_valid_detection_var
    default_valid_detection = wset_default_valid_detection_var.get()
    
def set_continue_deleting():
    global continue_deleting, wset_continue_deleting_var
    continue_deleting = wset_continue_deleting_var.get()
        
def set_set_hatch_to_zero():
    global set_hatch_to_zero, wset_set_hatch_to_zero_var,\
        hatch_alignment, wset_hatch_alignment_var, wset_hatch_alignment_check,\
        info_df
    set_hatch_to_zero = wset_set_hatch_to_zero_var.get()
    hatch_alignment = 1-set_hatch_to_zero
    # remove hatch aligment
    if hatch_alignment == 0:
        answer_hatch = tk.messagebox.askyesno(title = 'Setting Hatch alignment',
                            message = 'Setting hatch. to zero will remove previous anotations. \n Do you want to continue?')
    else:
        answer_hatch = False
        
    if answer_hatch: 
        info_df['Hatch'] = 0
    print(hatch_alignment)
    
    wset_hatch_alignment_var.set(hatch_alignment)
    if set_hatch_to_zero == 1: wset_hatch_alignment_check.config(state='disabled',
                                                                 selectcolor = 'grey')
    else: wset_hatch_alignment_check.config(state=tk.NORMAL,
                                            selectcolor = 'white')
    
def set_auxin():
    global addition_time, wset_auxin_entry, info_df, metadata_df
    
    try:
        addition_time = float(wset_auxin_entry.get())
    except:
        addition_time = np.nan
        
    print(addition_time)
        
    # Save results
    metadata_df.loc['Auxin addition'] = addition_time
    
    
#### TOP WINDOW: BOXPLOT    
def open_condition_selection():
    global n_molts, wset_molts_entry, condition_listbox, conditions_selected, \
        boxplot_autosave_var, boxplot_stats_var, option_clicked, molts_to_plot, \
        boxplot_molts_to_plot_var, boxplot_molts_to_plot_entry, boxplot_plot_on_var,\
        boxplot_set_group, barplot_set_group, barplot_plot_on_var, barplot_percentage_var,\
        pairplot_plot_on_var, pairplot_regression_var, pairplot_set_group,\
        stats_df, pairplot_logistic_check, pairplot_logistic, pairplot_logistic_var,\
        pairplot_outliers_var, pairplot_outliers, pairplot_sameplot_var,\
        boxplot_selection_var, boxplot_shift_var
        
    # Creating window
    window_boxplot_selection = tk.Toplevel(window_GUI)
    window_boxplot_selection.configure(bg = '#F9F9F9')
    window_boxplot_selection.title(option_clicked+' condition selection')
    # Creating listbox
    condition_listbox = tk.Listbox(window_boxplot_selection)
    for condition in conditions_unique:
        condition_listbox.insert(tk.END, condition)
        
        
    boxplot_autosave_var = tk.IntVar(master = window_GUI)
    boxplot_autosave_var.set(1) 
    boxplot_autosave_check = tk.Checkbutton(master = window_boxplot_selection,
                                 text = 'Autosave',
                                 variable = boxplot_autosave_var,
                                 bg = '#F9F9F9',
                                 onvalue = 1,
                                 offvalue = 0,
                                 command = boxplot_autosave)

    
    if option_clicked == 'boxplot': 
        boxplot_stats_var = tk.IntVar(master = window_GUI)
        boxplot_stats_var.set(boxplot_plot_stats) 
        boxplot_stats_check = tk.Checkbutton(master = window_boxplot_selection,
                                     text = 'Plot significant',
                                     variable = boxplot_stats_var,
                                     bg = '#F9F9F9',
                                     onvalue = 1,
                                     offvalue = 0,
                                     command = boxplot_stats)
        
        if ('stats_df' in globals()):
            if (len(stats_df) == 0): 
                boxplot_stats_check.config(state='disabled')
                boxplot_stats_var.set(0) 
            else:
                boxplot_stats_check.config(state='normal')
        else:
            boxplot_stats_check.config(state='disabled')
            boxplot_stats_var.set(0) 
            
                
        
        boxplot_molts_to_plot_var = tk.IntVar(master = window_GUI)
        boxplot_molts_to_plot_var.set(molts_to_plot) 
        boxplot_molts_to_plot_entry = tk.Entry(master = window_boxplot_selection,
                                        width = 4,
                                        bd = 3,
                                        justify='center')
        boxplot_molts_to_plot_entry.insert(tk.END, molts_to_plot)
        boxplot_molts_to_plot_entry.bind(keys_action[0], lambda event:set_molts_to_plot())

        
        boxplot_molts_to_plot_button = tk.Button(master = window_boxplot_selection,
                                            command = set_molts_to_plot,
                                            height = 1,
                                            width = 9,
                                            text = 'Set molts')
        
        boxplot_on_options = ['State','Stage']
        boxplot_plot_on_var = tk.StringVar(master = window_GUI)
        boxplot_plot_on_var.set(boxplot_on_options[0])
        boxplot_plot_on_menu = tk.OptionMenu(window_boxplot_selection, 
                                    boxplot_plot_on_var, 
                                    *boxplot_on_options,
                                    command = set_boxplot_on)
        # invalid_menu.configure(state='disabled', anchor='w')
        boxplot_plot_on_menu.config(width = 5, anchor='w')
        boxplot_plot_on_label = tk.Label(master = window_boxplot_selection, 
                                       text = 'Group', 
                                       bg = '#F9F9F9',
                                       width = 5)
        
        
        boxplot_selection_options = ['Box','Violin','Swarm','Strip','Bx+Sw','Vl+Sw','Bx+St','Vl+St']
        boxplot_selection_var = tk.StringVar(master = window_GUI)
        boxplot_selection_var.set(boxplot_selection_options[0])
        boxplot_selection_menu = tk.OptionMenu(window_boxplot_selection, 
                                    boxplot_selection_var, 
                                    *boxplot_selection_options,
                                    command = set_boxplot_selection)
        # invalid_menu.configure(state='disabled', anchor='w')
        boxplot_selection_menu.config(width = 5, anchor='w')
        boxplot_selection_label = tk.Label(master = window_boxplot_selection, 
                                       text = 'Type', 
                                       bg = '#F9F9F9',
                                       width = 5)
        
        boxplot_shift_options = [-2, -1, 0, 1, 2]
        boxplot_shift_var = tk.IntVar(master = window_GUI)
        boxplot_shift_var.set(0)
        boxplot_shift_menu = tk.OptionMenu(window_boxplot_selection, 
                                    boxplot_shift_var, 
                                    *boxplot_shift_options,
                                    command = set_boxplot_shift)
        # invalid_menu.configure(state='disabled', anchor='w')
        boxplot_shift_menu.config(width = 5, anchor='w')
        boxplot_shift_label = tk.Label(master = window_boxplot_selection, 
                                       text = 'Shift', 
                                       bg = '#F9F9F9',
                                       width = 5)
        
    if option_clicked == 'barplot':  
        barplot_on_options = ['Molts','Dead','Classes', 'Valid', 'Sub 4M']
        barplot_plot_on_var = tk.StringVar(master = window_GUI)
        barplot_plot_on_var.set(barplot_on_options[0])
        boxplot_plot_on_menu = tk.OptionMenu(window_boxplot_selection, 
                                    barplot_plot_on_var, 
                                    *barplot_on_options,
                                    command = set_barplot_on)
        # invalid_menu.configure(state='disabled', anchor='w')
        boxplot_plot_on_menu.config(width = 5, anchor='w')
        boxplot_plot_on_label = tk.Label(master = window_boxplot_selection, 
                                       text = 'Group', 
                                       bg = '#F9F9F9',
                                       width = 5)
        
        barplot_percentage_var = tk.IntVar(master = window_GUI)
        barplot_percentage_var.set(1) 
        barplot_percentage_check = tk.Checkbutton(master = window_boxplot_selection,
                                     text = 'As percentages',
                                     variable = barplot_percentage_var,
                                     bg = '#F9F9F9',
                                     onvalue = 1,
                                     offvalue = 0,
                                     command = barplot_percentage)
        
    if option_clicked == 'pairplot':  
        pairplot_on_options = ['Times','Durations','Custom']
        pairplot_plot_on_var = tk.StringVar(master = window_GUI)
        pairplot_plot_on_var.set(pairplot_on_options[0])
        boxplot_plot_on_menu = tk.OptionMenu(window_boxplot_selection, 
                                    pairplot_plot_on_var, 
                                    *pairplot_on_options,
                                    command = set_pairplot_on)
        # invalid_menu.configure(state='disabled', anchor='w')
        boxplot_plot_on_menu.config(width = 5, anchor='w')
        boxplot_plot_on_label = tk.Label(master = window_boxplot_selection, 
                                       text = 'Group', 
                                       bg = '#F9F9F9',
                                       width = 5)
        
        pairplot_regression_var = tk.IntVar(master = window_GUI)
        pairplot_regression_var.set(1) 
        pairplot_regression_check = tk.Checkbutton(master = window_boxplot_selection,
                                     text = 'Regression',
                                     variable = pairplot_regression_var,
                                     bg = '#F9F9F9',
                                     onvalue = 1,
                                     offvalue = 0,
                                     command = pairplot_regression)
        
        pairplot_logistic_var = tk.IntVar(master = window_GUI)
        pairplot_logistic_var.set(pairplot_logistic)
        pairplot_logistic_check = tk.Checkbutton(master = window_boxplot_selection,
                                     text = 'Logistic',
                                     variable = pairplot_logistic_var,
                                     bg = '#F9F9F9',
                                     onvalue = 1,
                                     offvalue = 0,
                                     command = pairplot_logistic_set)
        if pairplot_regression_var.get()==0:
            pairplot_logistic_check.config(state = 'disabled') 
        else:
            pairplot_logistic_check.config(state = 'normal') 
            
        pairplot_outliers_var = tk.IntVar(master = window_GUI)
        pairplot_outliers_var.set(pairplot_outliers)
        pairplot_outliers_check = tk.Checkbutton(master = window_boxplot_selection,
                                     text = 'Filter outliers',
                                     variable = pairplot_outliers_var,
                                     bg = '#F9F9F9',
                                     onvalue = 1,
                                     offvalue = 0,
                                     command = pairplot_outliers_set)
        
        pairplot_sameplot_var = tk.IntVar(master = window_GUI)
        pairplot_sameplot_var.set(0)
        pairplot_sameplot_check = tk.Checkbutton(master = window_boxplot_selection,
                                     text = 'Plot together',
                                     variable = pairplot_sameplot_var,
                                     bg = '#F9F9F9',
                                     onvalue = 1,
                                     offvalue = 0,
                                     command = pairplot_sameplot_set)
        
        # Creating buttons
        pairplot_custom_button = tk.Button(master = window_boxplot_selection,
                                        command = select_custom_pairplot,
                                        height = 1,
                                        width = 15,
                                        text = 'Select stages')
        
    # Creating buttons
    listbox_delete_button = tk.Button(master = window_boxplot_selection,
                                        command = delete_list_element,
                                        height = 2,
                                        width = 15,
                                        text = 'Delete')
    
    listbox_up_button = tk.Button(master = window_boxplot_selection,
                                        command = upward_list_element,
                                        height = 2,
                                        width = 15,
                                        text = 'Up')
    
    listbox_down_button = tk.Button(master = window_boxplot_selection,
                                        command = downward_list_element,
                                        height = 2,
                                        width = 15,
                                        text = 'Down')
        
    listbox_plot_button = tk.Button(master = window_boxplot_selection,
                                        command = run_selected_plot,
                                        height = 2,
                                        width = 15,
                                        text = 'Plot')
    

        
    
    # Creating the structure
    condition_listbox.grid(row = 0, column = 0, rowspan = 4)
    listbox_delete_button.grid(row = 0, column = 1, columnspan = 2)
    listbox_up_button.grid(row = 1, column = 1, columnspan = 2)
    listbox_down_button.grid(row = 2, column = 1, columnspan = 2)
    listbox_plot_button.grid(row = 3, column = 1, columnspan = 2)
    boxplot_autosave_check.grid(row = 11, column = 1, columnspan = 2, sticky = tk.W)
    if option_clicked == 'boxplot':  
        boxplot_stats_check.grid(row = 8, column = 1,  columnspan = 2, sticky = tk.W)
        boxplot_shift_label.grid(row = 7, column = 1, sticky = tk.W)
        boxplot_shift_menu.grid(row = 7, column = 2, sticky = tk.E)
        
        boxplot_plot_on_label.grid(row = 5, column = 1, sticky = tk.W)
        boxplot_plot_on_menu.grid(row = 5, column = 2, sticky = tk.E)
        boxplot_selection_label.grid(row = 6, column = 1, sticky = tk.W)
        boxplot_selection_menu.grid(row = 6, column = 2, sticky = tk.E)
        boxplot_molts_to_plot_entry.grid(row = 4, column = 1, sticky = tk.W)
        boxplot_molts_to_plot_button.grid(row = 4, column = 2, sticky = tk.E)

        
    if option_clicked == 'barplot':
        boxplot_plot_on_label.grid(row = 5, column = 1, sticky = tk.W)
        boxplot_plot_on_menu.grid(row = 5, column = 2, sticky = tk.E)
        barplot_percentage_check.grid(row = 6, column = 1,  columnspan = 2, sticky = tk.W)
        
    if option_clicked == 'pairplot':
        boxplot_plot_on_label.grid(row = 5, column = 1, sticky = tk.W)
        boxplot_plot_on_menu.grid(row = 5, column = 2, sticky = tk.E)
        pairplot_custom_button.grid(row = 6, column = 1,  columnspan = 2, sticky = tk.W)
        pairplot_regression_check.grid(row = 7, column = 1,  columnspan = 2, sticky = tk.W)
        pairplot_logistic_check.grid(row = 8, column = 1,  columnspan = 2, sticky = tk.W)
        pairplot_outliers_check.grid(row = 9, column = 1,  columnspan = 2, sticky = tk.W)
        pairplot_sameplot_check.grid(row = 10, column = 1,  columnspan = 2, sticky = tk.W)
        
        

def open_boxplot_selection():
    global option_clicked
    option_clicked = 'boxplot' 
    open_condition_selection()
    
def open_barplot_selection():
    global option_clicked
    option_clicked = 'barplot' 
    open_condition_selection()
    
def open_pairplot_selection():
    global option_clicked
    option_clicked = 'pairplot' 
    open_condition_selection()
    
# Define validity of point
def boxplot_autosave():
    global boxplot_autosave_var
    choice = boxplot_autosave_var.get()
    # boxplot_autosave_sel = choice
    
def boxplot_stats():
    global boxplot_stats_var, boxplot_plot_stats
    choice = boxplot_stats_var.get()
    boxplot_plot_stats = choice
    
def delete_list_element():
    global condition_listbox
    condition_listbox.delete(tk.ANCHOR)
    return

def upward_list_element():
    global condition_listbox
    pos = condition_listbox.curselection()[0]
    name = condition_listbox.get(tk.ANCHOR)
    # print(pos)
    # print(name)
    condition_listbox.delete(pos)
    condition_listbox.insert(max(0,pos-1), name)
    # condition_listbox.select_anchor(pos-1)
    # condition_listbox.selection_set(pos-1)
    # condition_listbox.event_generate("<<ListboxSelect>>")
    # condition_listbox.activate(pos-1)
    # # condition_listbox.selection_set(tk.ANCHOR,2)
    # pos = condition_listbox.curselection()[0]
    # name = condition_listbox.get(tk.ANCHOR)
    # print(pos)
    # print(name)
    return

def downward_list_element():
    global condition_listbox
    pos = condition_listbox.curselection()[0]
    name = condition_listbox.get(tk.ANCHOR)
    condition_listbox.delete(pos)
    condition_listbox.insert(min(condition_listbox.size(),pos+1), name)
    return

def set_molts_to_plot():
    global molts_to_plot, boxplot_molts_to_plot_var, boxplot_molts_to_plot_entry
    molts_to_plot = int(boxplot_molts_to_plot_entry.get())
    boxplot_molts_to_plot_entry.delete(0, tk.END)
    boxplot_molts_to_plot_entry.insert(tk.END, molts_to_plot)
    
def set_boxplot_on(choice):
    global boxplot_plot_on_var, boxplot_on_options, boxplot_set_group
    choice = boxplot_plot_on_var.get()
    boxplot_set_group = choice
    
def set_boxplot_shift(choice):
    global boxplot_shift_var, boxplot_shift_options
    choice = boxplot_shift_var.get()
    boxplot_shift_var.set(choice)
    
def set_boxplot_selection(choice):
    global boxplot_selection_var, boxplot_selection_options
    choice = boxplot_selection_var.get()
    boxplot_selection_var.set(choice)
    
def set_barplot_on(choice):
    global barplot_plot_on_var, barplot_on_options, barplot_set_group
    choice = barplot_plot_on_var.get()
    barplot_set_group = choice
    
def barplot_percentage():
    global barplot_percentage_var
    choice = barplot_percentage_var.get()
    
def set_pairplot_on(choice):
    global pairplot_plot_on_var, pairplot_on_options, pairplot_set_group
    choice = pairplot_plot_on_var.get()
    pairplot_set_group = choice
    
def pairplot_regression():
    global pairplot_regression_var, pairplot_logistic_check, pairplot_logistic,\
        pairplot_logstic_var
    choice = pairplot_regression_var.get()
    if choice  == 1:
        pairplot_logistic_check.config(state = 'normal')
        pairplot_logistic_var.set(pairplot_logistic)
    else:
        pairplot_logistic_check.config(state = 'disabled')
        pairplot_logistic_var.set(0)
    
def pairplot_logistic_set():
    global pairplot_logistic_var, pairplot_logistic
    choice = pairplot_logistic_var.get()
    pairplot_logistic = choice
    
def pairplot_outliers_set():
    global pairplot_outliers_var, pairplot_outliers
    choice = pairplot_outliers_var.get()
    pairplot_outliers = choice
    
def pairplot_sameplot_set():
    global pairplot_sameplot_var
    choice = pairplot_sameplot_var.get()
    
def select_custom_pairplot():
    global window_GUI, info_df, pairplot_custom_selection, pairplot_listbox, stages_list
    pairplot_custom_selection = tk.Toplevel(window_GUI)
    pairplot_custom_selection.configure(bg = '#F9F9F9')
    pairplot_custom_selection.title('Select ')
    # Creating listbox
    stages_list = info_df.columns[3:]
    pairplot_listbox = tk.Listbox(pairplot_custom_selection,
                                          selectmode=tk.MULTIPLE, exportselection=0)
    for stage in stages_list:
        pairplot_listbox.insert(tk.END, stage)    
        
    pairplot_submit_button = tk.Button(master = pairplot_custom_selection,
                                        command = select_custom_pairplot_submit,
                                        height = 1,
                                        width = 15,
                                        text = 'Select condition')
        
    pairplot_listbox.grid(row = 0, column = 0, rowspan = 8)
    pairplot_submit_button.grid(row = 8, column = 0, sticky = tk.E)
        
def select_custom_pairplot_submit():
    global pairplot_custom_selection, pairplot_listbox, stages_list, stages_pairplot_sel,\
        pairplot_set_group, pairplot_plot_on_var
    cursor_sel = pairplot_listbox.curselection()
    stages_pairplot_sel = [stages_list[k] for k in cursor_sel]
    # Set as custom
    pairplot_set_group = 'Custom'
    pairplot_plot_on_var.set(pairplot_set_group)
    # Destroy
    pairplot_custom_selection.destroy()

def run_selected_plot():
    global condition_listbox, conditions_selected, window_boxplot_selection,\
            option_clicked
    conditions_selected = condition_listbox.get(0,tk.END)
    # window_boxplot_selection.destroy()
    if option_clicked == 'boxplot':
        generate_boxplot()
    elif option_clicked == 'barplot':
        generate_barplot()
    elif option_clicked == 'pairplot':
        generate_pairplot()
    return

    
    
    

    
#### MAIN WINDOW
# Initialisating the GUI with the plot
if ('basename' in locals()) | ('basename' in globals()):
    create_fig(sample_sel)
    plot_annotation(sample_sel)
else:
    larval_states = ('Hatch','M1','M2','M3')
    info_df = pd.DataFrame(data=np.ones([4,4]), columns = larval_states)
    
    fig = plt.figure(figsize = (image_width, image_height),
              dpi = 200)
    fig_subplot = fig.add_subplot(111)
    # font0.set_family(family[0])
    fig_subplot.text(0.1,0.75,'PyLuc ', fontsize = 20)
    fig_subplot.text(0.32,0.75,'v1.8.3', fontsize = 10)
    fig_subplot.text(0.1,0.5,'A luciferase assay reader', fontsize = 15)
    fig_subplot.text(0.6,0.38,'in Python', fontsize = 15)    
    # fig_subplot.text(0.5,0.75,'🥔', fontproperties = font0, fontsize = 20)

    canvas = tkagg.FigureCanvasTkAgg(fig,
                                master = window_GUI)  
    canvas.draw()
    plt.close()
    
    canvas.get_tk_widget().grid(row = 2, column = 0, 
                                rowspan = 21, columnspan=8, 
                                padx=10, pady = 5)#,
    
    
#### WORM SELECTION
# Worm_selected entry window
sample_sel_entry = tk.Entry(master = window_GUI,
                            width = 8,
                            bd = 5,
                            justify='center')

sample_sel_entry.bind(keys_action[0], lambda event:plot_worm_goto())
bindtags = sample_sel_entry.bindtags()
sample_sel_entry.bindtags((bindtags[0], bindtags[1], bindtags[3]))
sample_sel_entry.insert(tk.END, sample_sel+1)


position_sel_entry = tk.Entry(master = window_GUI,
                            width = 8,
                            bd = 5,
                            justify='center')
position_sel_entry.bind(keys_action[0], lambda event:plot_position_goto())
bindtags = position_sel_entry.bindtags()
position_sel_entry.bindtags((bindtags[0], bindtags[1], bindtags[3]))
position_sel_entry.insert(tk.END, info_df.index[sample_sel])

# Buttons
button_next = tk.Button(master = window_GUI,
                        command = plot_worm_next,
                        bg = '#CAEEC2', 
                        height = 2,
                        width = 14,
                        text = "Next worm \n(→)")

button_prev = tk.Button(master = window_GUI,
                        command = plot_worm_prev,
                        bg = '#CAEEC2', 
                        height = 2,
                        width = 14,
                        text = "Previous worm \n(←)")

button_goto = tk.Button(master = window_GUI,
                        command = plot_worm_goto,
                        bg = '#E5F6DF', 
                        height = 2,
                        width = 13,
                        text = "Select worm")

button_position = tk.Button(master = window_GUI,
                        command = plot_position_goto,
                        bg = '#E5F6DF', 
                        height = 2,
                        width = 13,
                        text = "Select position")

# Creating valid checkbox
valid_var = tk.IntVar(master = window_GUI)
valid_var.set(info_df.iloc[sample_sel, 1]) 
valid_check = tk.Checkbutton(master = window_GUI,
                             text = 'Valid (V)',
                             variable = valid_var,
                             bg = '#F9F9F9',
                             onvalue = 1,
                             offvalue = 0,
                             command = set_validity)

# Creating valid options dropdown
invalid_var = tk.StringVar(master = window_GUI)
invalid_var.set(invalid_var_options[0])
invalid_menu = tk.OptionMenu(window_GUI, 
                            invalid_var, 
                            *invalid_var_options[1:],
                            command = set_invalid_reasons)

# bindtags = invalid_menu.bindtags()
# invalid_menu.bindtags((bindtags[0], bindtags[1], bindtags[3]))
invalid_menu.configure(state='disabled', anchor='w')
invalid_menu.config(width = 10)

upper_label = tk.Label(master = window_GUI, 
                       text = ' ', 
                       bg = '#F9F9F9',
                       width = 10)

# Creating the structure
upper_label.grid(row = 0, column = 8)

button_prev.grid(row = 0 + 23*lower_interface, column = 1, rowspan = 2)
button_goto.grid(row = 0 + 23*lower_interface, column = 2, rowspan = 2)
sample_sel_entry.grid(row = 0 + 23*lower_interface, column = 3, rowspan = 2)
position_sel_entry.grid(row = 0 + 23*lower_interface, column = 4, rowspan = 2)
button_position.grid(row = 0 + 23*lower_interface, column = 5, rowspan = 2)
button_next.grid(row = 0 + 23*lower_interface, column = 6, rowspan = 2)
valid_check.grid(row = 0 + 23*lower_interface, column = 7, padx = 5, sticky = tk.SW)
invalid_menu.grid(row = 1 + 23*lower_interface, column = 7, padx = 2, sticky = tk.NW)


#### STATE SELECTION
# Button to clear
button_clear_all = tk.Button(master = window_GUI,
                        command = clear_all_annotations,
                        bg = '#FFB3B2', 
                        height = 1,
                        width = 20,
                        text = "Clear all annotations")

button_clear_state = tk.Button(master = window_GUI,
                        command = remove_molt,
                        bg = '#FECCA8', 
                        height = 1,
                        width = 20,
                        text = "Remove molt (R)")

# Button to select the mode
button_adjust_molt = tk.Button(master = window_GUI,
                        command = button_adjust_molt_fun,
                        bg = '#b3cde0', 
                        height = 1,
                        width = 13,
                        text = "Adjust molt (A)")

button_insert_molt = tk.Button(master = window_GUI,
                        command = button_insert_molt_fun,
                        bg = '#6497B1', 
                        height = 1,
                        width = 13,
                        text = "Insert molt (I)")

button_adjust_molt.config(relief=tk.SUNKEN, state='disabled')

button_undo_molt = tk.Button(master = window_GUI,
                        command = undo_action,
                        bg = '#E5F6DF', 
                        height = 3,
                        width = 14,
                        text = "Undo\n(⌫)")



# Creating dropdown
state_var = tk.StringVar(master = window_GUI)
state_var.set('Hatch')
state_menu = tk.OptionMenu(window_GUI, 
                            state_var, 
                            *larval_states,
                            command = set_state)
state_menu.config(width = 15)

# Showing current value and measure
state_label_var = tk.StringVar(master = window_GUI)
state_label_var.set(info_df.columns[3+state_number]+':\n'+\
                            str(info_df.iloc[sample_sel, 3+state_number].round(2)))
state_label = tk.Label(master = window_GUI, 
                       textvariable = state_label_var, 
                       bg = '#F9F9F9',
                       width = 10)

# Creating highlight checkbox
highlight_var = tk.IntVar(master = window_GUI)
highlight_var.set(info_df.iloc[sample_sel, 2]%2) 
highlight_check = tk.Checkbutton(master = window_GUI,
                             text = 'Highlight (H)',
                             variable = highlight_var,
                             bg = '#F9F9F9',
                             onvalue = 1,
                             offvalue = 0,
                             command = set_highlight)

# Creating highlight checkbox
highlight_mode_var = tk.IntVar(master = window_GUI)
highlight_mode_var.set(highlight_mode) 
highlight_mode_check = tk.Checkbutton(master = window_GUI,
                             text = 'Highlight mode',
                             variable = highlight_mode_var,
                             bg = '#F9F9F9',
                             onvalue = 1,
                             offvalue = 0,
                             command = set_highlight_mode)


# Creating the structure
button_clear_all.grid(row = 25, column = 1, pady = 5)
button_clear_state.grid(row = 26, column = 1, pady = 5)
button_adjust_molt.grid(row = 25, column = 2, pady = 5)
button_insert_molt.grid(row = 26, column = 2, pady = 5)
state_menu.grid(row = 25, column = 3, columnspan = 2, rowspan = 2)
state_label.grid(row = 25, column = 5, rowspan = 2)
highlight_check.grid(row = 25, column = 7, rowspan = 1, sticky = tk.W)
highlight_mode_check.grid(row = 26, column = 7, rowspan = 1, sticky = tk.W)
button_undo_molt.grid(row = 25, column = 6, rowspan = 2, pady = 5)



#### ADDITIONAL TOOLS
# Button to open and select
button_open = tk.Button(master = window_GUI,
                        command = open_file,
                        bg = '#ADD8E6', 
                        height = 2,
                        width = 18,
                        text = "Open file (O)")

# Advanced settings
button_settings = tk.Button(master = window_GUI,
                        command = open_settings,
                        bg = '#DBF3FA', 
                        height = 1,
                        width = 18,
                        text = "Advanced settings")

# Change plot scale
button_plot_scale = tk.Button(master = window_GUI,
                        command = set_plot_scale,
                        bg = '#F0F8FF', 
                        height = 1,
                        width = 18,
                        text = "Change plot scale (L)")

# Zoom
button_restart_plot = tk.Button(master = window_GUI,
                        command = restart_plot,
                        bg = '#F0F8FF', 
                        height = 1,
                        width = 18,
                        text = "Redraw plot (ESC)")

# Button to validation
button_validation = tk.Button(master = window_GUI,
                        command = validate_samples,
                        bg = '#DBFFE4', 
                        height = 1,
                        width = 18,
                        text = "Validate annotation")

# Button to statistics
button_controls = tk.Button(master = window_GUI,
                        command = define_controls,
                        bg = '#DBFFE4', 
                        height = 1,
                        width = 18,
                        text = "Define control/group")


# Button to statistics
button_statistics = tk.Button(master = window_GUI,
                        command = compute_stats,
                        bg = '#DBFFE4', 
                        height = 1,
                        width = 18,
                        text = "Compute statistics")

button_statistics.config(state='disabled')


# Button to barplot
button_generate_barplot = tk.Button(master = window_GUI,
                        command = open_barplot_selection,
                        bg = '#FFEFD8', 
                        height = 1,
                        width = 18,
                        text = "Generate barplot")


# Button to boxplot
button_generate_boxplot = tk.Button(master = window_GUI,
                        command = open_boxplot_selection,
                        bg = '#FFEFD8', 
                        height = 1,
                        width = 18,
                        text = "Generate boxplots")

# Button to heatmap 
button_generate_pairplot = tk.Button(master = window_GUI,
                        command = open_pairplot_selection,
                        bg = '#FFEFD8', 
                        height = 1,
                        width = 18,
                        text = "Generate pairplot")

# Button to heatmap 
button_generate_heatmap = tk.Button(master = window_GUI,
                        command = visualise_heatmaps,
                        bg = '#FFEFD8', 
                        height = 1,
                        width = 18,
                        text = "Generate heatmaps")

# Button to heatmap 
button_auxin_tools = tk.Button(master = window_GUI,
                        command = auxin_tools,
                        bg = '#E5CE83', 
                        height = 1,
                        width = 18,
                        text = "Auxin tools")

# Button to save trace
button_save_trace = tk.Button(master = window_GUI,
                        command = save_trace,
                        bg = '#FFEFD8', 
                        height = 2,
                        width = 18,
                        text = "Save trace")

# Button to save
button_toxlsx = tk.Button(master = window_GUI,
                        command = save_file_to_xlsx_button,
                        bg = '#ADD8E6', 
                        height = 2,
                        width = 18,
                        text = "Save annotation")

# Defining autosave
autosave_var = tk.IntVar(master = window_GUI)
autosave_var.set(0) 
autosave_check = tk.Checkbutton(master = window_GUI,
                             text = 'Autosave',
                             variable = autosave_var,
                             bg = '#F9F9F9',
                             onvalue = 1,
                             offvalue = 0,
                             command = set_autosave)

# Creating the structure
button_open.grid(row = 2, column = 8, padx=30)
button_settings.grid(row = 3, column = 8, padx=30)
button_plot_scale.grid(row = 6, column = 8, padx=30)
button_restart_plot.grid(row = 7, column = 8, padx=30)
button_validation.grid(row = 10, column = 8)
button_controls.grid(row = 11, column = 8)
button_statistics.grid(row = 12, column = 8)
button_generate_boxplot.grid(row = 15, column = 8)
button_generate_barplot.grid(row = 16, column = 8)
button_generate_pairplot.grid(row = 17, column = 8)
button_generate_heatmap.grid(row = 18, column = 8)
button_auxin_tools.grid(row = 19, column = 8)
button_save_trace.grid(row = 21, column = 8)
button_toxlsx.grid(row = 22, column = 8)
autosave_check.grid(row = 25 - 2*lower_interface, column = 8)

shortcut_text = tk.Text(master = window_GUI, 
                        borderwidth=0,
                        width = 120,
                        bg = '#F9F9F9',
                        height=1)
shortcut_text.tag_configure("bold", font="calibri 11 bold")

shortcut_text.insert('end', '(Default) Commands    ', 'bold') 
shortcut_text.insert('end', '1: Hatch selection    ') 
shortcut_text.insert('end', '2-7: M1-M6 (entry) selection    ') 
shortcut_text.insert('end', 'Up: Previous state    ') 
shortcut_text.insert('end', 'Down: Next state    ') 
shortcut_text.insert('end', 'Right click (hold): Zoom in    ') 

shortcut_text.configure(state='disabled', font = 'calibri 11')
shortcut_text.grid(row = 28, column = 0, columnspan = 10,
                    pady = 2, padx = 25, sticky = tk.W)

# Button to show documentation
button_documentation = tk.Button(master = window_GUI,
                        command = gui.documentation.show_documentation,
                        bg = '#F9F9F9', 
                        width = 3,
                        borderwidth = 0,
                        text = "Doc")

button_documentation.grid(row = 26, column = 8, sticky = tk.E, 
                          rowspan = 3, padx = 25, pady = 2)

###### BINDING KEYS
# Move by worms
window_GUI.bind(keys_action[2], lambda event:plot_worm_next())
window_GUI.bind(keys_action[3], lambda event:plot_worm_prev())

# Move by state
def set_state_prev():
    global state_var, state_number, state_label_var, state_menu
    state_number = max(state_number-1,0)
    state_var.set(larval_states[state_number])
    state_label_var.set(info_df.columns[3+state_number]+':\n'+\
                        str(info_df.iloc[sample_sel, 3+state_number].round(2)))
    state_menu.config(bg = plt_colours[(state_number+1)//2-1])
    
def set_state_next():
    global state_var, state_number, state_label_var, state_menu
    state_number = min(state_number+1,len(larval_states)-1)
    state_var.set(larval_states[state_number])
    state_label_var.set(info_df.columns[3+state_number]+':\n'+\
                        str(info_df.iloc[sample_sel, 3+state_number].round(2)))
    state_menu.config(bg = plt_colours[(state_number+1)//2-1])
    
window_GUI.bind(keys_action[4], lambda event:set_state_prev())
window_GUI.bind(keys_action[5], lambda event:set_state_next())

# Set to molts
def set_hatch():
    global state_var, state_number
    state_number = 0
    state_var.set(larval_states[state_number])    
    state_menu.config(bg = plt_colours[(state_number+1)//2-1])

    
def set_m1():
    global state_var, state_number, n_molts, state_label_var
    if n_molts>0:
        state_number = 1
        state_var.set(larval_states[state_number])
        state_label_var.set(info_df.columns[3+state_number]+':\n'+\
                            str(info_df.iloc[sample_sel, 3+state_number].round(2)))
        state_menu.config(bg = plt_colours[(state_number+1)//2-1])
    
def set_m2():
    global state_var, state_number, n_molts, state_label_var
    if n_molts>1:
        state_number = 3
        state_var.set(larval_states[state_number])
        state_label_var.set(info_df.columns[3+state_number]+':\n'+\
                            str(info_df.iloc[sample_sel, 3+state_number].round(2)))
        state_menu.config(bg = plt_colours[(state_number+1)//2-1])
        
def set_m3():
    global state_var, state_number, n_molts, state_label_var
    if n_molts>2:
        state_number = 5
        state_var.set(larval_states[state_number])
        state_label_var.set(info_df.columns[3+state_number]+':\n'+\
                            str(info_df.iloc[sample_sel, 3+state_number].round(2)))
        state_menu.config(bg = plt_colours[(state_number+1)//2-1])
        
def set_m4():
    global state_var, state_number, n_molts, state_label_var
    if n_molts>3:
        state_number = 7
        state_var.set(larval_states[state_number])
        state_label_var.set(info_df.columns[3+state_number]+':\n'+\
                            str(info_df.iloc[sample_sel, 3+state_number].round(2)))
        state_menu.config(bg = plt_colours[(state_number+1)//2-1])
        
def set_m5():
    global state_var, state_number, n_molts, state_label_var
    if n_molts>4:
        state_number = 9
        state_var.set(larval_states[state_number])
        state_label_var.set(info_df.columns[3+state_number]+':\n'+\
                            str(info_df.iloc[sample_sel, 3+state_number].round(2)))
        state_menu.config(bg = plt_colours[(state_number+1)//2-1])
        
def set_m6():
    global state_var, state_number, n_molts, state_label_var
    if n_molts>5:
        state_number = 11
        state_var.set(larval_states[state_number])
        state_label_var.set(info_df.columns[3+state_number]+':\n'+\
                            str(info_df.iloc[sample_sel, 3+state_number].round(2)))
        state_menu.config(bg = plt_colours[(state_number+1)//2-1])
    

window_GUI.bind(keys_molt[0], lambda event:set_hatch())
window_GUI.bind(keys_molt[1], lambda event:set_m1())
window_GUI.bind(keys_molt[2], lambda event:set_m2())
window_GUI.bind(keys_molt[3], lambda event:set_m3())
window_GUI.bind(keys_molt[4], lambda event:set_m4())
window_GUI.bind(keys_molt[5], lambda event:set_m5())
window_GUI.bind(keys_molt[6], lambda event:set_m6())

## Shortcuts for functions
window_GUI.bind(keys_feature[0], lambda event:restart_plot())
window_GUI.bind(keys_feature[1], lambda event:set_plot_scale())
window_GUI.bind(keys_feature[2], lambda event:remove_molt())
window_GUI.bind(keys_feature[3], lambda event:open_file())
window_GUI.bind(keys_feature[4], lambda event:button_insert_molt_fun())
window_GUI.bind(keys_feature[5], lambda event:button_adjust_molt_fun())
window_GUI.bind(keys_action[1], lambda event:undo_action())


# # Define validity of point
def key_valid():
    global valid_check, valid_var, info_df, sample_sel
    info_df.iloc[sample_sel,1] = 1- info_df.iloc[sample_sel,1]
    valid_var.set(info_df.iloc[sample_sel,1])
    set_validity()
    
window_GUI.bind(keys_feature[6], lambda event:key_valid())

# # Define validity of point
def key_highlight():
    global highlight_check, highlight_var, info_df, sample_sel
    info_df.iloc[sample_sel,2] = 1- info_df.iloc[sample_sel,2]%2
    highlight_var.set(info_df.iloc[sample_sel,2]%2)
    set_highlight()
    
window_GUI.bind(keys_feature[7], lambda event:key_highlight())


#### RUN THE GUI
# Acting on close
def on_closing():
    global postbackup_file, autosave_var, output_file, output_file, info_df, measure_df,\
        annotation_file, metadata_df, stats_df, summary_df, measure_detrend_df, sample_sel_0 
            
    if ('postbackup_file' in locals()) | ('postbackup_file' in globals()):
        info_df.to_excel(postbackup_file)
        
    if ('output_file' in globals()):
        if autosave_var.get() == 1:
            # Remove position
            if 'sample_sel_0' in globals():
                info_df.iloc[sample_sel_0, 2] = info_df.iloc[sample_sel_0, 2]-2
        
            # Save position
            info_df.iloc[sample_sel, 2] = info_df.iloc[sample_sel, 2]+2
            
            save_file_to_xlsx(output_file, info_df, measure_df)
            if 'stats_df' not in globals(): stats_df = []
            else: 
                if isinstance(stats_df, pd.DataFrame): 
                    stats_df.to_excel(stats_file, sheet_name = 'stats_df')
            if 'summary_df' not in globals(): summary_df = []
            else:
                if isinstance(summary_df, pd.DataFrame): 
                    summary_df.to_excel(summary_file, sheet_name = 'summary_df')
            save_annotation_to_xlsx(annotation_file, info_df, measure_df, measure_detrend_df, 
                                    metadata_df, stats_df, summary_df)
    window_GUI.destroy()
window_GUI.protocol('WM_DELETE_WINDOW', on_closing)

if compiling: pyi_splash.close()
window_GUI.focus_force()
window_GUI.mainloop()

