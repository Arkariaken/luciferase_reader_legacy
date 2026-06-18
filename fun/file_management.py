# -*- coding: utf-8 -*-
"""
Created on Thu Jun  9 13:55:31 2022

@author: moraluca
"""

import os
import scipy.io as io
import pandas as pd
import numpy as np
import string
from pandas import Series
from itertools import product

# Supporting functions
from fun.processing import invalid_detection
from fun.default_parameters import time_unit_conversion

### MAIN FUNCTIONS
# Loading measure file
def dataset_loading(filename, first_file = 0):
        
    basename_list = []
    for filename_sel in filename:
        (main_dir, basename) = os.path.split(filename_sel)
        basename_list.append(basename[:-4])
    # Define the basename of the file
    if len(filename) == 1:
        basename = basename_list[0]
    elif len(filename) == 2:
        comparison = [x==y for (x,y) in zip(basename_list[0],basename_list[1])]
        basename = basename_list[0][0:sum(comparison)-1]
        if first_file == 1:
            basename_list = [basename_list[1], basename_list[0]]
    
    # Check for folders and create them if necessary
    (heatmap_folder, trace_folder, boxplot_folder, backup_folder) =\
        ('Heatmaps', 'Traces', 'Boxplots', 'Backup')
    for output_folder in [heatmap_folder, trace_folder, boxplot_folder, backup_folder]:
        folder_dir = os.path.join(main_dir, output_folder)
        if not os.path.exists(folder_dir):
            os.mkdir(folder_dir)
            
    # Output directories
    output_file = os.path.join(main_dir,basename+'_results.xlsx')
    annotation_file = os.path.join(main_dir,basename+'_annotation.xlsx')
    stats_file = os.path.join(main_dir,basename+'_stats.xlsx')
    summary_file = os.path.join(main_dir,basename+'_summary.xlsx')
            
    # Backup directories
    prebackup_file = os.path.join(main_dir,backup_folder,basename+'_results_backup_pre.xlsx')
    postbackup_file = os.path.join(main_dir,backup_folder,basename+'_results_backup_post.xlsx')
        
    # Loading file
    measure_file = os.path.join(main_dir,basename_list[0]+'.txt')
    position_file = os.path.join(main_dir,basename_list[0]+'_pd.xlsx')
    
    ##### PROCESING DF
    # Find where are the values
    # measure_df = pd.read_csv(measure_file, sep = '\r\n', header = None, squeeze = True, engine= 'python')
    measure_df = pd.read_csv(measure_file, sep = '\r\n', header = None, engine= 'python').squeeze('columns')
    starting_index = measure_df.loc[measure_df.str.contains('Time/Pos')].index[0]
    measure_df = measure_df[starting_index:].apply(lambda x: Series(x.split('\t')))
    column_names = measure_df.iloc[0,1:].astype(float)
    index_names = measure_df.iloc[1:,0].str.strip()
    measure_df = measure_df.iloc[1:,1:].astype(int)
    measure_df.columns = column_names
    measure_df.index = index_names
    
    if len(filename) > 1:
        for basename_list_sel in basename_list[1:]:
            # Loading file
            measure_file_c = os.path.join(main_dir,basename_list_sel+'.txt')
            
            ##### PROCESING DF
            # Find where are the values
            # measure_df_c = pd.read_csv(measure_file_c, sep = '\r\n', header = None, squeeze = True, engine= 'python')
            measure_df_c = pd.read_csv(measure_file_c, sep = '\r\n', header = None, engine= 'python').squeeze('columns')
            starting_index = measure_df_c.loc[measure_df_c.str.contains('Time/Pos')].index[0]
            measure_df_c = measure_df_c[starting_index:].apply(lambda x: Series(x.split('\t')))
            time_shift = measure_df.columns[-1]+measure_df_c.columns[1]
            column_names = measure_df_c.iloc[0,1:].astype(float) + time_shift
            index_names = measure_df_c.iloc[1:,0].str.strip()
            measure_df_c = measure_df_c.iloc[1:,1:].astype(int)
            measure_df_c.columns = column_names
            measure_df_c.index = index_names
            
            measure_df = pd.concat([measure_df, measure_df_c], axis = 1)
            
            addition_time = np.round(time_shift/time_unit_conversion,2)
    else:
        addition_time = np.nan
            
    return measure_df, position_file, output_file, prebackup_file, postbackup_file,\
        heatmap_folder, trace_folder, boxplot_folder, backup_folder, stats_file,\
        summary_file, main_dir, annotation_file, measure_file, addition_time
            
# Defining molts
def states_array(n_molts):
    molt_names = [x+y for (x,y) in product('M',np.arange(1,n_molts+1).astype(str))]
    larval_states = [x+y for (x,y) in product(molt_names,['_entry','_exit'])]
    larval_states.insert(0,'Hatch')
    larval_periods = [x+y for (x,y) in product(['I','M'],np.arange(1,n_molts+1).astype(str))]
    larval_periods = list(np.array(larval_periods).reshape([2, n_molts]).T.flatten())
    larval_periods = larval_periods + [x+y for (x,y) in product(['L'],np.arange(1,n_molts+1).astype(str))]
    return molt_names, larval_states, larval_periods

# Loading/ Creating info_df
def info_df_loading(measure_df, output_file, position_file, larval_states, 
                    default_molt_detection, default_valid_detection, n_molts,
                    molt_detection_th = 0.8):
    # Reshaping position_df to get a two columns matrix that relates position with condition
    if os.path.exists(output_file):
        info_df = pd.read_excel(output_file, header = 0, index_col = 0) 
        common_elements = list(set(info_df.index).intersection(measure_df.index))
        common_elements = info_df.index[info_df.index.isin(common_elements)]
        measure_df = measure_df.loc[common_elements]
        info_df = info_df.loc[common_elements]
        if info_df.columns.isin(['Highlight']).sum()==0: info_df.insert(2, 'Highlight', 0)
        measure_df = measure_df.loc[(~info_df['Condition'].isna()).index]
    
    else:
        info_df = pd.read_excel(position_file, header = 0, index_col = 0)
        info_df = info_df.reset_index().melt(id_vars = 'index', value_name = 'Condition')
        info_df['Position'] = info_df['index'] + info_df['variable'].astype(str).str.zfill(2) 
        info_df = info_df.drop(labels = ['index','variable'], axis = 1)
        info_df = info_df.set_index('Position', drop = True)
    
        # Creating additional metrics
        info_df['is_valid'] =  (~info_df['Condition'].isna()).astype(int)
        info_df['Highlight'] =  0
        info_df[larval_states] = np.nan
        
        # Removing conditionless wells
        measure_df = measure_df.loc[~info_df['Condition'].isna()]
        info_df = info_df.loc[~info_df['Condition'].isna()]
        
        
        # Adjusting for uneven elements
        idx_common = sorted(list(set(info_df.index).intersection(measure_df.index)))
        measure_df = measure_df.loc[idx_common]
        info_df = info_df.loc[idx_common]
         
        # if default_molt_detection: info_df, measure_df = molt_detection(info_df, measure_df, n_molts, molt_detection_th)
        if default_molt_detection: 
            # from cnn.cnn_molt_v1 import molt_detection_CNN # Import here to avoid loading Tensorflow when not required
            from cnn.cnn_molt_v4 import molt_detection_CNN # Import here to avoid loading Tensorflow when not required
            info_df = molt_detection_CNN(measure_df, info_df, n_molts = n_molts)
        if default_valid_detection: info_df, measure_df = invalid_detection(info_df, measure_df)
    
    # Order by row
    rev_index = np.argsort([info_df.index[k][1:]+info_df.index[k][0] for k in range(0, len(info_df.index))])
    info_df = info_df.iloc[rev_index]
    measure_df = measure_df.iloc[rev_index]
       
    return measure_df, info_df

# Loading measure file
def backwards_reader(filename, read_measure_df = False, row_dir = True):
    # Read file
    (main_dir, basename) = os.path.split(filename[0])
    basename = basename[:-4]
    
    # Check for folders and create them if necessary
    (heatmap_folder, trace_folder, boxplot_folder, backup_folder) =\
        ('Heatmaps', 'Traces', 'Boxplots', 'Backup')
    for output_folder in [heatmap_folder, trace_folder, boxplot_folder, backup_folder]:
        folder_dir = os.path.join(main_dir, output_folder)
        if not os.path.exists(folder_dir):
            os.mkdir(folder_dir)
            
    # Output directories
    output_file = os.path.join(main_dir,basename+'_results.xlsx')
    annotation_file = os.path.join(main_dir,basename+'_annotation.xlsx')
    stats_file = os.path.join(main_dir,basename+'_stats.xlsx')
    summary_file = os.path.join(main_dir,basename+'_summary.xlsx')
            
    # Backup directories
    prebackup_file = os.path.join(main_dir,backup_folder,basename+'_results_backup_pre.xlsx')
    postbackup_file = os.path.join(main_dir,backup_folder,basename+'_results_backup_post.xlsx')
    
    # Reading the file
    mat_file = io.loadmat(filename[0])

    measure_file = os.path.join(main_dir,basename+'.txt')
    
    if (os.path.exists(measure_file))&(read_measure_df):
        # measure_df = pd.read_csv(measure_file, sep = '\r\n', header = None, squeeze = True, engine= 'python')
        measure_df = pd.read_csv(measure_file, sep = '\r\n', header = None, engine= 'python').squeeze('columns')
        starting_index = measure_df.loc[measure_df.str.contains('Time/Pos')].index[0]
        measure_df = measure_df[starting_index:].apply(lambda x: Series(x.split('\t')))
        column_names = measure_df.iloc[0,1:].astype(float)
        index_names = measure_df.iloc[1:,0].str.strip()
        measure_df = measure_df.iloc[1:,1:].astype(int)
        measure_df.columns = column_names
        measure_df.index = index_names
        
        measure_detrend_df =  measure_df.rolling(5,  center = True, min_periods = 1, axis = 1).median() /\
                              measure_df.rolling(73, center = True, min_periods = 1, axis = 1).mean()
    
        
    else:
        # Load the data with pseudovalues            
        if row_dir == True:
            pseudopos = product(list(string.ascii_uppercase[0:16]), np.arange(1,25).astype(str))
            pseudopos = [x+y.zfill(2) for (x,y) in  pseudopos]
        else:
            pseudopos = product(np.arange(1,25).astype(str),list(string.ascii_uppercase[0:16]))
            pseudopos = [x+y.zfill(2) for (y,x) in  pseudopos]
        pseudotime = (np.arange(0,mat_file['X'].shape[0])*mat_file['sampleRate'][0][0]*time_unit_conversion).round(1)
        
        index_names = pseudopos[0:mat_file['X'].shape[1]]
        # Generating measure_df
        measure_df= pd.DataFrame(data = mat_file['X'].T, columns = pseudotime,
                                 index = index_names)
        
        # Generating measure_detrend_df
        measure_detrend_df = pd.DataFrame(data = mat_file['Xc'].T, columns = pseudotime,
                                 index = index_names)
        
    # Creating the molt names
    molt_names, larval_states, larval_periods = states_array(n_molts = 4)
    
    # Generating info_df
    # Loading labelled information
    hatches = mat_file['Hatch']
    molts = mat_file['Molt'].reshape([8,mat_file['Molt'].shape[2]])
    
    if hatches.shape[1]!=molts.shape[1]:
        print('Appending a zero')
        hatches = np.append(hatches, 0)
        
    if np.ndim(hatches) == 1:
        hatches = hatches[None,:]

    
    # Creating the matrix
    info_df = pd.DataFrame(index = index_names)
    
    # Filling the matrix
    info_df['Condition'] = [k[0] for k in mat_file['samples'].squeeze()]
    info_df['is_valid'] = mat_file['valid'].squeeze()
    info_df['Highlight'] = 0
    info_df[larval_states]  = ((np.concatenate([hatches,molts]).T-1)*mat_file['sampleRate'][0][0]).round(2)
    
    metadata_df = pd.DataFrame(data = mat_file['sampleRate'][0][0], columns = ['Value'], index = ['Sampling period (h)'])
    metadata_df.loc['Number of molts'] = 4
    
    # Adding a fake addition time, but later can be modified
    addition_time = np.nan
    metadata_df.loc['Auxin addition'] = addition_time

    
    # Save info_df
    if not os.path.exists(output_file):
        save_file_to_xlsx(output_file, info_df, measure_df)
    if not os.path.exists(annotation_file):
        save_annotation_to_xlsx(annotation_file, info_df, measure_df, measure_detrend_df, 
                                    metadata_df = metadata_df)
        
    return measure_df, info_df, output_file, prebackup_file, postbackup_file,\
        heatmap_folder, trace_folder, boxplot_folder, backup_folder, stats_file,\
        main_dir, measure_detrend_df, molt_names, larval_states, larval_periods,\
        annotation_file, metadata_df, addition_time, summary_file

def annotation_reader(filename, n_molts):
    # Read file
    (main_dir, basename) = os.path.split(filename[0])
    basename = basename[:-16]
    
    # Read annotation file
    annotation_list = pd.read_excel(filename[0], header = 0, index_col = 0, sheet_name = None, engine='openpyxl')

    # Check for folders and create them if necessary
    (heatmap_folder, trace_folder, boxplot_folder, backup_folder) =\
        ('Heatmaps', 'Traces', 'Boxplots', 'Backup')
    for output_folder in [heatmap_folder, trace_folder, boxplot_folder, backup_folder]:
        folder_dir = os.path.join(main_dir, output_folder)
        if not os.path.exists(folder_dir):
            os.mkdir(folder_dir)
            
    # Output directories
    output_file = os.path.join(main_dir,basename+'_results.xlsx')
    annotation_file = os.path.join(main_dir,basename+'_annotation.xlsx')
    stats_file = os.path.join(main_dir,basename+'_stats.xlsx')
    summary_file = os.path.join(main_dir,basename+'_summary.xlsx')
            
    # Backup directories
    prebackup_file = os.path.join(main_dir,backup_folder,basename+'_results_backup_pre.xlsx')
    postbackup_file = os.path.join(main_dir,backup_folder,basename+'_results_backup_post.xlsx')
    
    
    # Create
    measure_df = annotation_list['measure_df']
    measure_detrend_df = annotation_list['measure_detrend_df']
    info_df = annotation_list['info_df']
    metadata_df = annotation_list['metadata_df']
    if metadata_df.index.isin(['Auxin addition']).sum()!=0:
        addition_time = metadata_df.loc['Auxin addition'].values[0]
    else:
        addition_time = np.nan
    
    n_molts = int(metadata_df.loc['Number of molts'].values[0])
    molt_names, larval_states, larval_periods = states_array(n_molts = n_molts)
    
    if any('summary_df' in key for key in annotation_list.keys()):
        summary_df = annotation_list['summary_df']
    else:
        summary_df = []
        
    if any('stats_df' in key for key in annotation_list.keys()):
        stats_df = annotation_list['stats_df']
    else:
        stats_df = []
    
    return measure_df, info_df, output_file, prebackup_file, postbackup_file,\
        heatmap_folder, trace_folder, boxplot_folder, backup_folder, stats_file,\
        summary_file, main_dir, measure_detrend_df, molt_names, larval_states, \
        larval_periods, annotation_file, metadata_df, addition_time, summary_df,\
        stats_df, n_molts
        
        
def gather_metadata(measure_file, time_unit_conversion, n_molts, addition_time):
    metadata_df = pd.DataFrame(data = [], columns = ['Value'])
    # Read file
    # metadata_raw = pd.read_csv(measure_file, sep = '\r\n', header = None, squeeze = True, engine= 'python')
    metadata_raw = pd.read_csv(measure_file, sep = '\r\n', header = None, engine= 'python').squeeze('columns')
    
    # Extract time
    index_sel = metadata_raw.loc[metadata_raw.str.contains('Measurement')].index[0]
    metadata_df.loc['Time'] = metadata_raw[index_sel].split('Time: ')[1].split(',')[0]
    
    #
    index_sel = metadata_raw.loc[metadata_raw.str.contains('Repeats')].index[0]
    metadata_df.loc['Repeats'] = int(metadata_raw[index_sel].split('..  ')[1])
    
    #
    index_sel = metadata_raw.loc[metadata_raw.str.contains('Cycle Time')].index[0]
    metadata_df.loc['Sampling period (s)'] = float(metadata_raw[index_sel].split('..  ')[1].split('  ')[0])
    metadata_df.loc['Sampling period (h)'] = np.round(float(metadata_raw[index_sel].split('..  ')[1].split('  ')[0])/time_unit_conversion,4)
        
    #
    index_sel = metadata_raw.loc[metadata_raw.str.contains('Total Time')].index[0]
    metadata_df.loc['Total time (s)'] = float(metadata_raw[index_sel].split('..  ')[1].split('  ')[0])
    metadata_df.loc['Total time (h)'] = np.round(float(metadata_raw[index_sel].split('..  ')[1].split('  ')[0])/time_unit_conversion,4)
    
    metadata_df.loc['Time_unit_conversion'] = time_unit_conversion
    metadata_df.loc['Number of molts'] = n_molts
    
    metadata_df.loc['Auxin addition']  = addition_time
    
    return metadata_df
        
        
##### SAVING
        
# Save output file
def save_file_to_xlsx(output_file, info_df, measure_df):
    # Saving only if there is an actual file
    if info_df.shape != (4,4):
        info_df.to_excel(output_file, sheet_name = 'info_df')
    
# Save output file
def save_annotation_to_xlsx(annotation_file, info_df, measure_df, measure_detrend_df, 
                            metadata_df = [], stats_df = [], summary_df = []):
    # Saving only if there is an actual file
    if info_df.shape != (4,4):
        if os.path.exists(annotation_file):
            try:
                writer_ctx = pd.ExcelWriter(annotation_file,engine="openpyxl",mode="a",if_sheet_exists="replace")
            except Exception:
                # File exists but is not a valid xlsx (e.g. corrupted or empty) — overwrite it
                writer_ctx = pd.ExcelWriter(annotation_file,engine="openpyxl",mode="w")
            with writer_ctx as writer:
                info_df.to_excel(writer, sheet_name = 'info_df')
                measure_df.to_excel(writer, sheet_name = 'measure_df')
                measure_detrend_df.to_excel(writer, sheet_name = 'measure_detrend_df')
                if len(metadata_df)!= 0:
                    metadata_df.to_excel(writer, sheet_name = 'metadata_df')
                if len(stats_df)!= 0:
                    stats_df.to_excel(writer, sheet_name = 'stats_df')
                if len(summary_df)!= 0:
                    summary_df.to_excel(writer, sheet_name = 'summary_df')
        else:
            with pd.ExcelWriter(annotation_file) as writer:  
                info_df.to_excel(writer, sheet_name = 'info_df')
                measure_df.to_excel(writer, sheet_name = 'measure_df')
                measure_detrend_df.to_excel(writer, sheet_name = 'measure_detrend_df')
                if len(metadata_df)!= 0:
                    metadata_df.to_excel(writer, sheet_name = 'metadata_df')
                if len(stats_df)!= 0:
                    stats_df.to_excel(writer, sheet_name = 'stats_df')
                if len(summary_df)!= 0:
                    summary_df.to_excel(writer, sheet_name = 'summary_df')
        