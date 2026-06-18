# -*- coding: utf-8 -*-
"""
Created on Thu Jun  9 23:53:26 2022

@author: moraluca
"""

import os
import numpy as np
import pandas as pd
import scipy.signal as sig
from tensorflow.keras.layers import Dense, Conv1D, BatchNormalization, Activation, GlobalAveragePooling1D, Input, Concatenate, Add, UpSampling1D, Multiply
from tensorflow.keras.models import Model

import matplotlib.pyplot as plt

from fun.default_parameters import time_unit_conversion, set_hatch_to_zero, correction_molt

import warnings
warnings.filterwarnings("ignore")

#### ARCHITECHTURE
def cbr(x, out_layer, kernel, stride, dilation):
    x = Conv1D(out_layer, kernel_size=kernel, dilation_rate=dilation, strides=stride, padding="same")(x)
    x = BatchNormalization()(x)
    x = Activation("relu")(x)
    return x

def se_block(x_in, layer_n):
    x = GlobalAveragePooling1D()(x_in)
    x = Dense(layer_n//8, activation="relu")(x)
    x = Dense(layer_n, activation="sigmoid")(x)
    x_out=Multiply()([x_in, x])
    return x_out

def resblock(x_in, layer_n, kernel, dilation, use_se=True):
    x = cbr(x_in, layer_n, kernel, 1, dilation)
    x = cbr(x, layer_n, kernel, 1, dilation)
    if use_se:
        x = se_block(x, layer_n)
    x = Add()([x_in, x])
    return x  

def Unet(input_shape=(None,1)):
    layer_n = 16
    kernel_size = 5
    depth = 2

    input_layer = Input(input_shape)    
    
    ########## Encoder
    x = cbr(input_layer, layer_n, kernel_size, 1, 1)#1000
    for i in range(depth):
        x = resblock(x, layer_n, kernel_size, 1)
    out_0 = x

    x = cbr(x, layer_n*2, kernel_size, 1, 1)
    for i in range(depth):
        x = resblock(x, layer_n*2, kernel_size, 1)
    out_1 = x
 
    x = cbr(x, layer_n*2, kernel_size, 1, 1)
    for i in range(depth):
        x = resblock(x, layer_n*2, kernel_size, 1)
    
    ########### Decoder
    x = Concatenate()([x, out_1])
    x = cbr(x, layer_n*2, kernel_size, 1, 1)

    x = UpSampling1D(1)(x)
    x = Concatenate()([x, out_0])
    x = cbr(x, layer_n, kernel_size, 1, 1)    
    
    #classifier
    x = Conv1D(2, kernel_size=kernel_size, strides=1, padding="same")(x)
    out = Activation("softmax")(x)
    
    model = Model(input_layer, out)
    
    return model


#### LOADING MODEL AND WEIGHTS
model_name = 'CNN_w144_version1'
window_size = 144

# Create a new model instance
molt_CNN = Unet()

# Restore the weights
molt_CNN.load_weights(os.path.join('cnn',model_name))

#### ACTUAL MOLT DETECTION

def molt_detection_CNN(measure_df, info_df, comb_threshold = 1.5, filter_size= 7, 
                       n_molts = 4, edge_trimming = True):
    # Count number of integer sets
    n_sets = measure_df.shape[1]//window_size
    
    # Define dummy sets
    pred_sel = np.ones(measure_df.shape)

    # Select data
    data_f = np.log10(measure_df.iloc[:,:n_sets*window_size]+1)
    data_b = np.log10(measure_df.iloc[:,measure_df.shape[1]-n_sets*window_size:]+1)
    data_i = np.log10(measure_df.iloc[:,int((measure_df.shape[1]-n_sets*window_size)/2+window_size/2)+np.arange(0,window_size*(n_sets-1))]+1)

    # Window and reshape
    windowed_data_f = data_f.values.reshape(-1,window_size,1)
    windowed_data_b = data_b.values.reshape(-1,window_size,1)
    windowed_data_i = data_i.values.reshape(-1,window_size,1)
    
    # Predict using CNN
    pred_f = np.argmax((molt_CNN.predict(windowed_data_f)+molt_CNN.predict(windowed_data_f[:,::-1,:])[:,::-1,:])/2, axis=2).reshape(-1)
    pred_b = np.argmax((molt_CNN.predict(windowed_data_b)+molt_CNN.predict(windowed_data_b[:,::-1,:])[:,::-1,:])/2, axis=2).reshape(-1)
    pred_i = np.argmax((molt_CNN.predict(windowed_data_i)+molt_CNN.predict(windowed_data_i[:,::-1,:])[:,::-1,:])/2, axis=2).reshape(-1)

    # Reshape back
    pred_f = pred_f.reshape(-1,window_size*n_sets)
    pred_b = pred_b.reshape(-1,window_size*n_sets)
    pred_i = pred_i.reshape(-1,window_size*(n_sets-1))


    # Combine
    pred_sel[:,:n_sets*window_size] = pred_f
    pred_sel[:,measure_df.shape[1]-n_sets*window_size:] = pred_sel[:,measure_df.shape[1]-n_sets*window_size:] + pred_b
    pred_sel[:,int((measure_df.shape[1]-n_sets*window_size)/2+window_size/2)+np.arange(0,window_size*(n_sets-1))] =\
        pred_sel[:,int((measure_df.shape[1]-n_sets*window_size)/2+window_size/2)+np.arange(0,window_size*(n_sets-1))] + pred_i

    # Create dummy variable
    pred_sel_t = pred_sel.copy()

    # Select molts on combined threshold
    pred_sel = pred_sel>comb_threshold

    # Remove spurious molts
    pred_sel = sig.convolve2d(pred_sel.astype(int),np.ones([1,filter_size]),'same')/filter_size>.5
    
    # Adjust the edges
    if edge_trimming:  
        pred_sel[:filter_size//2+1] = pred_sel_t[:filter_size//2+1]
        pred_sel[-filter_size//2-1:] = pred_sel_t[-filter_size//2-1:]
        
    # Computing the values
    putative_molts = pd.DataFrame(data = 1 - pred_sel, index = measure_df.index,
                                  columns = measure_df.columns)
    
    
    # Finding events
    events = putative_molts.astype(float).diff(axis = 1)
    # events = 2*_central_diff(putative_molts.astype(float))
    
    # Fix sometimes wrong hatching
    # events.loc[events.idxmax(axis = 1)>events.idxmin(axis = 1),events.columns[0]]=1
    events.loc[events.idxmax(axis = 1)<events.idxmin(axis = 1),events.columns[0]]=-1

    # Determining the events
    arg_entries = np.where(events == 1)
    arg_exits = np.where(events == -1)
    entries_vec = np.round(measure_df.columns[arg_entries[1]]/time_unit_conversion,2).astype(float)
    exits_vec = np.round(measure_df.columns[arg_exits[1]]/time_unit_conversion,2).astype(float)
    
    for iloc_sel  in np.arange(0,measure_df.shape[0]):
        
        entries = np.round(entries_vec[arg_entries[0]==iloc_sel],2)
        exits = np.round(exits_vec[arg_exits[0]==iloc_sel],2)
        
        entries = np.round(entries_vec[arg_entries[0]==iloc_sel],2)
        exits = np.round(exits_vec[arg_exits[0]==iloc_sel],2)
        
        entries = entries[:min(entries.shape[0], n_molts)]
        exits = exits[:min(exits.shape[0], n_molts+1)]
        
        info_df.iloc[iloc_sel,np.arange(4,2*n_molts+4,2)[0:entries.shape[0]]] = entries - correction_molt
        if (np.shape(entries)[0]>0) & (np.shape(exits)[0]>0):
            if entries[0]<exits[0]:
                # info_df.iloc[iloc_sel,2] = 0
                info_df.iloc[iloc_sel,np.arange(5,2*n_molts+4,2)[0:exits.shape[0]]] = exits - correction_molt
            else:
                info_df.iloc[iloc_sel,np.arange(3,2*n_molts+4,2)[0:exits.shape[0]]] = exits - correction_molt
        
    # Remove undesired zeros
    zeros_subset = info_df.iloc[:,3:4+2*n_molts]
    zeros_subset[zeros_subset<0] = 0
    info_df.iloc[:,3:4+2*n_molts] = zeros_subset
    
    return info_df
    

# ###
# comb_threshold = 1.5
# filter_size= 7
# n_molts = 4
# edge_trimming = True

# # Count number of integer sets
# n_sets = measure_df.shape[1]//window_size

# # Define dummy sets
# pred_sel = np.ones(measure_df.shape)

# # Select data
# data_f = measure_df.iloc[:,:n_sets*window_size]
# data_b = measure_df.iloc[:,measure_df.shape[1]-n_sets*window_size:]
# data_i = measure_df.iloc[:,int((measure_df.shape[1]-n_sets*window_size)/2+window_size/2)+np.arange(0,window_size*(n_sets-1))]

# # Window and reshape
# windowed_data_f = data_f.values.reshape(-1,window_size,1)
# windowed_data_b = data_b.values.reshape(-1,window_size,1)
# windowed_data_i = data_i.values.reshape(-1,window_size,1)

# # Predict using CNN
# pred_f = np.argmax((molt_CNN.predict(windowed_data_f)+molt_CNN.predict(windowed_data_f[:,::-1,:])[:,::-1,:])/2, axis=2).reshape(-1)
# pred_b = np.argmax((molt_CNN.predict(windowed_data_b)+molt_CNN.predict(windowed_data_b[:,::-1,:])[:,::-1,:])/2, axis=2).reshape(-1)
# pred_i = np.argmax((molt_CNN.predict(windowed_data_i)+molt_CNN.predict(windowed_data_i[:,::-1,:])[:,::-1,:])/2, axis=2).reshape(-1)

# # Reshape back
# pred_f = pred_f.reshape(-1,window_size*n_sets)
# pred_b = pred_b.reshape(-1,window_size*n_sets)
# pred_i = pred_i.reshape(-1,window_size*(n_sets-1))


# # Combine
# pred_sel[:,:n_sets*window_size] = pred_f
# pred_sel[:,measure_df.shape[1]-n_sets*window_size:] = pred_sel[:,measure_df.shape[1]-n_sets*window_size:] + pred_b
# pred_sel[:,int((measure_df.shape[1]-n_sets*window_size)/2+window_size/2)+np.arange(0,window_size*(n_sets-1))] =\
#     pred_sel[:,int((measure_df.shape[1]-n_sets*window_size)/2+window_size/2)+np.arange(0,window_size*(n_sets-1))] + pred_i

# # Create dummy variable
# pred_sel_t = pred_sel.copy()

# # Select molts on combined threshold
# pred_sel = pred_sel>comb_threshold

# # Remove spurious molts
# pred_sel = sig.convolve2d(pred_sel.astype(int),np.ones([1,filter_size]),'same')/filter_size>.5

# # Adjust the edges
# if edge_trimming:  
#     pred_sel[:filter_size//2+1] = pred_sel_t[:filter_size//2+1]
#     pred_sel[-filter_size//2-1:] = pred_sel_t[-filter_size//2-1:]
    
# # Computing the values
# putative_molts = pd.DataFrame(data = 1 - pred_sel, index = measure_df.index,
#                               columns = measure_df.columns)


# # Finding events
# events = putative_molts.astype(float).diff(axis = 1)
# # events = 2*_central_diff(putative_molts.astype(float))

# # Fix sometimes wrong hatching
# # events.loc[events.idxmax(axis = 1)>events.idxmin(axis = 1),events.columns[0]]=1
# events.loc[events.idxmax(axis = 1)<events.idxmin(axis = 1),events.columns[0]]=-1

# # Determining the events
# arg_entries = np.where(events == 1)
# arg_exits = np.where(events == -1)
# entries_vec = np.round(measure_df.columns[arg_entries[1]]/time_unit_conversion,2).astype(float)
# exits_vec = np.round(measure_df.columns[arg_exits[1]]/time_unit_conversion,2).astype(float)

# # for iloc_sel  in np.arange(0,measure_df.shape[0]):
    
# iloc_sel = 0
# entries = np.round(entries_vec[arg_entries[0]==iloc_sel],2)
# exits = np.round(exits_vec[arg_exits[0]==iloc_sel],2)

# entries = entries[:min(entries.shape[0], n_molts)]
# exits = exits[:min(entries.shape[0], n_molts+1)]

# info_df.iloc[iloc_sel,np.arange(3,2*n_molts+3,2)[0:entries.shape[0]]] = entries - correction_molt
# if (np.shape(entries)[0]>0) & (np.shape(exits)[0]>0):
#     if entries[0]<exits[0]:
#         info_df.iloc[iloc_sel,2] = 0
#         info_df.iloc[iloc_sel,np.arange(4,2*n_molts+3,2)[0:exits.shape[0]]] = exits + correction_molt
#     else:
#         info_df.iloc[iloc_sel,np.arange(2,2*n_molts+3,2)[0:exits.shape[0]]] = exits + correction_molt


# # # Check not empty
# # if (np.shape(entries)[0]>0) & (np.shape(exits)[0]>0):
# #     if entries[0]<exits[0]: set_hatch_to_zero_inner = 1
# #     else: set_hatch_to_zero_inner = 0
# # # set_hatch_to_zero_inner = 0
# # hatch_adapt = set_hatch_to_zero|set_hatch_to_zero_inner

# # entries = np.round(entries_vec[arg_entries[0]==iloc_sel][1-hatch_adapt:],2)
# # if hatch_adapt: exits = np.round(exits_vec[arg_exits[0]==iloc_sel][1-hatch_adapt:],2)
# # else: exits = np.round(exits_vec[arg_exits[0]==iloc_sel],2)

# # # Rescaling event
# # if entries.shape[0] > n_molts: entries = entries[:4]
# # if hatch_adapt:
# #     if exits.shape[0] > n_molts: exits = exits[:4]
# # else:
# #     if exits.shape[0] > n_molts+1: exits = exits[:5]

# # # Saving
# # info_df.iloc[iloc_sel,np.arange(3,2*n_molts+3,2)[0:entries.shape[0]]] = entries - correction_molt
# # if hatch_adapt:
# #     info_df.iloc[iloc_sel,2] = 0
# #     info_df.iloc[iloc_sel,np.arange(4,2*n_molts+3,2)[0:exits.shape[0]]] = exits + correction_molt
# # else:
# #     info_df.iloc[iloc_sel,np.arange(2,2*n_molts+3,2)[0:exits.shape[0]]] = exits + correction_molt

# plt.plot(measure_df.iloc[iloc_sel,:].index/time_unit_conversion, measure_df.iloc[iloc_sel,:].values)
# plt.plot(measure_df.iloc[iloc_sel,:].index/time_unit_conversion, pred_sel[iloc_sel,:]*2000)

# plt.axvline(exits[0], color = 'red')
# plt.axvline(exits[1], color = 'orange')

# plt.axvline(entries[0], color = 'green')
# plt.axvline(entries[1], color = 'cyan')