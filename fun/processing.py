# -*- coding: utf-8 -*-
"""
Created on Thu Jun  9 13:56:06 2022

@author: moraluca
"""

import numpy as np
from fun.default_parameters import *

# Invalid samples detection
def invalid_detection(info_df, measure_df, threshold = 50):
    valid = measure_df.mean(axis = 1) < threshold
    info_df.loc[valid.values, 'is_valid'] = 0
    return info_df, measure_df

# Detect molt
def molt_detection(info_df, measure_df, n_molts = 4, molt_detection_th = 0.8): 
    print('running_molt_detection')
    # Computing the detrended data
    measure_furtherdt_df =  measure_df.rolling(11,  center = True, min_periods = 1, axis = 1).median() /\
                            measure_df.rolling(73, center = True, min_periods = 1, axis = 1).mean()
    
    # 
    
    # Computing local properties
    local_domain = measure_furtherdt_df.rolling(73, center = True, min_periods = 1, axis = 1).mean()
    molt_measure = local_domain - measure_furtherdt_df
    # Thresholding
    # putative_molts = molt_measure>molt_measure.max()/4
    # putative_molts = ((molt_measure.T>molt_measure.std(axis = 1)*.8).T).astype(float)
    putative_molts = (measure_furtherdt_df<molt_detection_th).astype(float)

    # Removing outliers
    putative_molts = putative_molts.rolling(15, center = True, min_periods = 1,axis = 1).mean()>.5
    
    # Finding events
    events = putative_molts.astype(float).diff(axis = 1)
    # events = 2*_central_diff(putative_molts.astype(float))
    
    # Fix sometimes wrong hatching
    events.loc[events.idxmax(axis = 1)>events.idxmin(axis = 1),events.columns[0]]=1

    
    # Determining the events
    arg_entries = np.where(events == 1)
    arg_exits = np.where(events == -1)
    entries_vec = np.round(measure_df.columns[arg_entries[1]]/time_unit_conversion,2).astype(float)
    exits_vec = np.round(measure_df.columns[arg_exits[1]]/time_unit_conversion,2).astype(float)
    

    for iloc_sel  in np.arange(0,measure_df.shape[0]):
        entries = np.round(entries_vec[arg_entries[0]==iloc_sel][1-set_hatch_to_zero:],2)
        if set_hatch_to_zero: exits = np.round(exits_vec[arg_exits[0]==iloc_sel][1-set_hatch_to_zero:],2)
        else: exits = np.round(exits_vec[arg_exits[0]==iloc_sel],2)
        
        # Rescaling event
        if entries.shape[0] > n_molts: entries = entries[:4]
        if set_hatch_to_zero:
            if exits.shape[0] > n_molts: exits = exits[:4]
        else:
            if exits.shape[0] > n_molts+1: exits = exits[:5]
    
        # Saving
        info_df.iloc[iloc_sel,np.arange(3,2*n_molts+3,2)[0:entries.shape[0]]] = entries - correction_molt
        if set_hatch_to_zero:
            info_df.iloc[iloc_sel,2] = 0
            info_df.iloc[iloc_sel,np.arange(4,2*n_molts+3,2)[0:exits.shape[0]]] = exits + correction_molt
        else:
            info_df.iloc[iloc_sel,np.arange(2,2*n_molts+3,2)[0:exits.shape[0]]] = exits + correction_molt

    return info_df, measure_df