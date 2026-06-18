# -*- coding: utf-8 -*-
"""
Created on Fri Jun 10 15:32:52 2022

@author: moraluca
"""

# Detect molt_additional_functions
def _trend_computation(df, rolling_short = 11, rolling_long = 71):
    df =  measure_df.rolling(rolling_short,  center = True, min_periods = 1, axis = 1).median() /\
          measure_df.rolling(rolling_long, center = True, min_periods = 1, axis = 1).mean()
    return df

def _central_diff(df):
    if len(df.shape)>1:
        df = (df.shift(-1, axis = 1) - df.shift(1, axis = 1))/2
    else:
        df = (df.shift(-1) - df.shift(1))/2
        
    return df



# Detect molt
def molt_detection_single():
    global info_df, measure_df, sample_sel, molt_detection_th
    # Computing the detrended data
    measure_furtherdt_df =  measure_df.rolling(11,  center = True, min_periods = 1, axis = 1).median() /\
                            measure_df.rolling(73, center = True, min_periods = 1, axis = 1).mean()
    
    # Computing local properties
    local_domain = measure_furtherdt_df.iloc[sample_sel].rolling(73, center = True, min_periods = 1).mean()
    molt_measure = local_domain - measure_furtherdt_df.iloc[sample_sel]
    # Thresholding
    # putative_molts = molt_measure>molt_measure.max()/4
    # putative_molts = molt_measure>molt_measure.std()*molt_detection_th
    putative_molts = (measure_furtherdt_df<molt_detection_th).astype(float)

    # Removing outliers
    putative_molts = putative_molts.rolling(15, center = True, min_periods = 1,axis = 1).mean()>.5
    
    # Finding events
    events = putative_molts.astype(float).diff(axis = 1)
    
    events.loc[events.idxmax(axis = 1)>events.idxmin(axis = 1),events.columns[0]] = 1
    
    events = events.iloc[sample_sel,:]

    # Determining the nature of the event
    entries = np.round(measure_df.columns[np.where(events == 1)[0][1-set_hatch_to_zero:]]/time_unit_conversion,2).astype(float)
    if set_hatch_to_zero: exits = np.round(measure_df.columns[np.where(events == -1)[0][1-set_hatch_to_zero:]]/time_unit_conversion,2).astype(float)
    else: exits = np.round(measure_df.columns[np.where(events == -1)[0]]/time_unit_conversion,2).astype(float)
    
    # Sometimes the zero point is not detected and issues happen
    # if events.idxmax(axis = 1)>events.idxmin(axis = 1): entries = np.append(0,entries)
    
    # Rescaling event
    if entries.shape[0] > n_molts: entries = entries[:4]
    if set_hatch_to_zero:
        if exits.shape[0] > n_molts: exits = exits[:4]
    else:
        if exits.shape[0] > n_molts+1: exits = exits[:5]
            
    # Saving
    info_df.iloc[sample_sel,np.arange(3,2*n_molts+3,2)[0:entries.shape[0]]] = entries - correction_molt
    if set_hatch_to_zero:
        info_df.iloc[sample_sel,2] = 0
        info_df.iloc[sample_sel,np.arange(4,2*n_molts+3,2)[0:exits.shape[0]]] = exits + correction_molt
    else:
        info_df.iloc[sample_sel,np.arange(2,2*n_molts+3,2)[0:exits.shape[0]]] = exits + correction_molt
